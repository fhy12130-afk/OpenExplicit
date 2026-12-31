import { invoke, isTauri } from "@tauri-apps/api/core";
import { listen } from "@tauri-apps/api/event";
import { getCurrentWebview } from "@tauri-apps/api/webview";
import { open } from "@tauri-apps/plugin-dialog";
import type {
  Artifact, Bridge, CheckReport, HardwareInfo, RunRequest, RunResult, Sense, Snippet, SolverEvent,
} from "../types";
import * as demo from "./preview";

export const preview = !isTauri();

export function detectHardware(solver: string): Promise<HardwareInfo> {
  return preview ? Promise.resolve(demo.hardware) : invoke("detect_hardware", {solver});
}

export function collectDecks(paths: string[]): Promise<string[]> {
  return preview ? Promise.resolve(paths.filter(p => /\.k$/i.test(p))) : invoke("collect_decks", {paths});
}

export function checkDeck(solver: string, path: string): Promise<CheckReport> {
  return preview ? Promise.resolve(demo.report(path)) : invoke("check_deck", {solver, path});
}

export function peekLines(solver: string, path: string, line: number): Promise<Snippet> {
  return preview ? Promise.resolve(demo.snippet(path)) : invoke("peek_lines", {solver, path, line, radius: 5});
}

export function run(request: RunRequest): Promise<RunResult> {
  if (preview) return demo.run(request);
  return invoke(request.backend === "ssh" ? "run_remote_ssh_job" : "start_job", {request});
}

export function sense(id: string, token: Sense): Promise<void> {
  return preview ? demo.sense(token) : invoke("send_sense_switch", {id, token});
}

export function cancel(id: string): Promise<void> {
  return preview ? demo.sense("stop") : invoke("cancel_job", {id});
}

export function artifacts(directory: string): Promise<Artifact[]> {
  return preview ? Promise.resolve(demo.artifacts(directory)) : invoke("list_artifacts", {directory});
}

export function external(tool: "paraview" | "lsprepost" | "folder", path: string, executable = ""): Promise<void> {
  if (preview) return Promise.reject("Desktop only · 仅桌面端可用");
  return invoke("open_external_tool", {tool, path, executable});
}

export function chain(deck: string, dynain: string): Promise<string> {
  return preview ? Promise.resolve(deck.replace(/\.k$/i, "_stage.k")) : invoke("chain_dynain", {deck, dynain});
}

export function bridge(dump: string, deck: string, executable: string, run: boolean, psid: number): Promise<Bridge> {
  if (preview) return Promise.reject("Desktop only · 仅桌面端可用");
  return invoke("generate_d3dump_bridge", {dump, deck, executable, run, psid});
}

export function subscribe(callback: (event: SolverEvent) => void) {
  if (preview) return Promise.resolve(demo.subscribe(callback));
  return listen<SolverEvent>("solver-event", event => callback(event.payload));
}

export function subscribeDrop(onHover: (hover: boolean) => void, onDrop: (paths: string[]) => void) {
  if (preview) return Promise.resolve(() => {});
  return getCurrentWebview().onDragDropEvent(({payload}) => {
    onHover(payload.type === "enter" || payload.type === "over");
    if (payload.type === "drop") onDrop(payload.paths);
  });
}

export async function pick(kind: "folder" | "decks" | "file" | "deck"): Promise<string[]> {
  if (preview) return demo.pick(kind);
  const result = await open({
    directory: kind === "folder",
    multiple: kind === "decks",
    filters: kind.startsWith("deck") ? [{name: "LS-DYNA", extensions: ["k", "K"]}] : [],
  });
  return result === null ? [] : Array.isArray(result) ? result : [result];
}

export function subscribeBusy(warn: () => void) {
  if (preview) return Promise.resolve(() => {});
  return listen("solver-busy", warn);
}
