#pragma once

#include "common/output_schedule.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>

namespace fhy {

// Host-only mailbox. The producer publishes one complete token with a
// same-directory rename. Claim that inode before acting, so a later command
// arriving during a slow checkpoint cannot be cleared by its predecessor.
class RuntimeControl {
    using Clock=std::chrono::steady_clock;
    std::filesystem::path inbox, claim;
    std::ofstream file;
    std::ostream* stream=nullptr;
    std::string command;
    bool paused=false, stopping=false, started=false;
    Clock::time_point start{};
    double first_step=0, target_step=0, target_time=0, elements=0;
    Step last{};
    double ke=0, ie=0, te=0;
    std::size_t eroded=0;

    bool take() {
        namespace fs=std::filesystem;
        if (!fs::exists(inbox)) return false;
        if (!fs::is_regular_file(inbox)) throw std::runtime_error("Control path must be a regular file");
        if (!fs::file_size(inbox)) return false;
        std::error_code ec;
        fs::rename(inbox,claim,ec);
        if (ec==std::errc::no_such_file_or_directory) return false;
#ifdef _WIN32
        if (ec==std::errc::permission_denied) return false; // producer still has the file open
#endif
        if (ec) throw fs::filesystem_error("Cannot claim control command",inbox,claim,ec);
        std::ifstream in(claim);
        if (!in) throw std::runtime_error("Cannot read control command: "+claim.string());
        command.clear();
        std::string extra;
        in>>std::setw(32)>>command;
        if ((in>>std::setw(2)>>extra) || (command!="pause" && command!="resume" &&
            command!="sw1" && command!="sw2" && command!="sw3" && command!="stop"))
            command="unknown";
        return true;
    }

    void send(const char* event) {
        const double cycles=last.step-first_step;
        const double ns=std::chrono::duration<double,std::nano>(Clock::now()-start).count();
        const double pct=target_step>0 ? last.step/target_step : target_time>0 ? last.time/target_time : 0;
        if (!std::isfinite(ke) || !std::isfinite(ie) || !std::isfinite(te))
            throw std::runtime_error("Nonfinite IPC energy");
        std::ostringstream line;
        line.imbue(std::locale::classic());
        line<<std::setprecision(17)<<"{\"event\":\""<<event<<"\",\"step\":"<<last.step
            <<",\"time_s\":"<<last.time<<",\"tend_s\":"<<target_time<<",\"dt_s\":"<<last.dt
            <<",\"pct\":"<<100*std::clamp(pct,0.,1.)<<",\"ke_j\":"<<ke
            <<",\"ie_j\":"<<ie<<",\"te_j\":"<<te<<",\"eroded_solids\":"<<eroded
            <<",\"ns_per_elem_cycle\":"<<(cycles>0 && elements>0 ? ns/(cycles*elements) : 0.)
            <<",\"sense_switch\":\""<<command<<"\",\"stopped\":"<<(stopping ? "true" : "false")<<"}\n";
        *stream<<line.str()<<std::flush;
        if (!*stream) throw std::runtime_error("IPC JSONL write failed");
    }

public:
    RuntimeControl(const std::string& jsonl,const std::string& path,const SolverConfig& cfg,
                   std::size_t count)
        : inbox(path), target_step(cfg.steps), target_time(cfg.tend), elements(double(count)) {
        const auto parents=[](const std::filesystem::path& p) {
            if (p.has_parent_path()) std::filesystem::create_directories(p.parent_path());
        };
        if (!path.empty()) {
            parents(inbox);
            claim=path+".processing."+std::to_string(Clock::now().time_since_epoch().count());
        }
        if (jsonl=="-") stream=&std::cerr;
        else if (!jsonl.empty()) {
            parents(jsonl);
            file.exceptions(std::ios::badbit|std::ios::failbit);
            file.open(jsonl);
            stream=&file;
        }
    }

    const std::string& current() const { return command; }

    template<class Handle>
    bool poll(Handle handle) {
        do {
            if (take()) {
                if (command=="pause") paused=true;
                if (command=="resume") paused=false;
                stopping=command=="stop";
                if (stream || stopping || command=="sw1" || command=="sw2" || command=="sw3")
                    handle(stopping);
                std::filesystem::remove(claim);
                command.clear();
                if (stopping) return true;
            }
            if (paused) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        } while (paused);
        return false;
    }

    void status(const Step& step,double kinetic,double internal,double total,std::size_t deleted) {
        last=step;
        ke=kinetic; ie=internal; te=total; eroded=deleted;
        if (!started) {
            start=Clock::now();
            first_step=step.step;
            started=true;
            send("init");
        } else send(command.empty() ? "progress" : "sense_switch");
    }

    void close() {
        if (stream && started) send("done");
        if (file.is_open()) file.close();
        stream=nullptr;
    }
};

} // namespace fhy
