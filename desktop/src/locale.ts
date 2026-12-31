import { createContext, useContext } from "react";
import type { Lang, MetalGpu, Status } from "./types";

export const Locale = createContext<Lang>("zh");
export function useText() {
  const lang = useContext(Locale);
  return (zh: string, en: string) => lang === "zh" ? zh : en;
}

export const statuses: Record<Status, [string, string]> = {
  checking: ["检查中", "Checking"], ready: ["就绪", "Ready"],
  blocked: ["已阻止", "Blocked"], running: ["运行中", "Running"],
  paused: ["已暂停", "Paused"], stopped: ["已终止", "Stopped"],
  success: ["已完成", "Complete"], failed: ["失败", "Failed"],
};

export function duration(seconds: number) {
  const s = Math.floor(seconds);
  const two = (n: number) => String(n).padStart(2, "0");
  return [Math.floor(s / 3600), Math.floor(s / 60) % 60, s % 60].map(two).join(":");
}
export function memory(mb: number) {
  return mb < 1024 ? Math.ceil(mb) + " MiB" : (mb / 1024).toFixed(1) + " GiB";
}
export function metalLabel(gpu: MetalGpu, t: ReturnType<typeof useText>) {
  return `${gpu.name} (Metal · ${memory(gpu.vram_total_mb)} ${t("共享显存", "shared")})`;
}
