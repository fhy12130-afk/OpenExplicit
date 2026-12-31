import { CirclePause, ListOrdered, Play, UploadCloud, X } from "lucide-react";
import { useEffect, useState } from "react";
import { basename, busy, percent, type Job } from "../types";
import { duration, useText } from "../locale";
import { formatLabel } from "../queue";
import { StatusBadge } from "./Shared";

export function Progress({job}: {job: Job}) {
  const [now, tick] = useState(Date.now);
  const active = job.status === "running";
  useEffect(() => {
    if (!active) return;
    const timer = setInterval(() => tick(Date.now()), 1000);
    return () => clearInterval(timer);
  }, [active]);
  const elapsed = Math.max(0, (now - (job.start || now)) / 1000);
  const pct = percent(job);
  const advance = pct - (job.events[0]?.pct ?? 0);
  return <div className="progress">
    <progress max="100" value={pct}/>
    <div className="row between mono muted">
      <span>{pct.toFixed(1)}%</span>
      <span>ETA {active && advance > 0 ? duration(elapsed * (100 - pct) / advance) : "—"}</span>
    </div>
  </div>;
}

export default function JobQueueSidebar({jobs, selected, choose, remove, playing, toggle, add, canRun}: {
  jobs: Job[]; selected: string; choose: (id: string) => void; remove: (id: string) => void;
  playing: boolean; toggle: () => void; add: () => void; canRun: boolean;
}) {
  const t = useText();
  return <aside className="queue">
    <div className="pane-title row"><ListOrdered/>{t("作业队列", "Job queue")}<span className="count ml-auto">{jobs.length}</span></div>
    <div className="queue-list scroll">
      {jobs.map((job, i) => <div className={"job " + (selected === job.id ? "selected" : "")} key={job.id}>
        <button className="job-select" aria-current={selected === job.id} title={job.deck} onClick={() => choose(job.id)}>
          <span className="row"><span className="mono muted">{String(i + 1).padStart(2, "0")}</span>
            <strong className="truncate">{basename(job.deck)}</strong>
            <span className="format-badge ml-auto">{formatLabel[job.format]}</span></span>
          {job.doe && <span className="mono truncate w-full">DOE · {Object.entries(job.doe.parameters)
            .map(([name, value]) => name + "=" + value).join(" · ")}</span>}
          <span className="row between"><StatusBadge job={job}/>
            <span className="muted mono uppercase">{job.config.backend} · {job.config.precision}</span>
          </span>
          {busy(job) && <Progress job={job}/>}
        </button>
        {!busy(job) && <button className="icon remove" title={t("移除作业", "Remove job")} onClick={() => remove(job.id)}><X/></button>}
      </div>)}
      <button className="drop-card" onClick={add}>
        <UploadCloud/>{t("拖入模型文件或文件夹", "Drop decks or folders")}
        <span className="mono">.k .key .dyn .inp .msh</span>
      </button>
    </div>
    <div className="queue-footer">
      <button className={playing ? "w-full" : "primary w-full"} onClick={toggle} disabled={!playing && !canRun}>
        {playing ? <><CirclePause/>{t("暂停派发", "Hold queue")}</> : <><Play/>{t("运行队列", "Run queue")}</>}
      </button>
      <p className="muted text-center">{playing ? t("当前作业将继续运行", "Current job continues on hold") : t("按顺序运行就绪作业", "Run ready jobs in order")}</p>
    </div>
  </aside>;
}
