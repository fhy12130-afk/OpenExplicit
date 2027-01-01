import { Box, Cpu, FilePlus2, FolderPlus, Grid2X2, Import, Moon, PanelsTopLeft, Settings2, Sun } from "lucide-react";
import { preview } from "../api/tauri";
import { metalLabel, useText } from "../locale";
import { metalGpus } from "../queue";
import type { HardwareInfo, Settings } from "../types";

export default function TopBar({hardware, settings, update, add, configure, bridge, studio, sweep, busy}: {
  sweep?: () => void;
  studio: () => void;
  hardware?: HardwareInfo; settings: Settings; update: (patch: Partial<Settings>) => void;
  add: (folder: boolean) => void; configure: () => void; bridge: () => void; busy: boolean;
}) {
  const t = useText();
  const metal = metalGpus(hardware)[0];
  const badge = metal ? metalLabel(metal, t)
    : hardware ? hardware.cpu_cores + " CPU" + (hardware.cuda_available ? " · CUDA" : "") : t("硬件", "Hardware");
  return <header className="topbar row">
    <div className="brand row"><Box/>OpenExplicit<span className="mono">3.0</span></div>
    <button className="studio-launcher" onClick={studio} disabled={busy}><PanelsTopLeft/>{t("模板工作室", "Template Studio")}</button>
    <button onClick={() => add(false)}><FilePlus2/>{t("添加模型", "Add decks")}</button>
    <button onClick={() => add(true)}><FolderPlus/>{t("批量导入", "Batch folder")}</button>
    <button onClick={bridge} disabled={busy}><Import/>{t("导入 d3dump", "Import d3dump")}</button>
    <button onClick={sweep} disabled={busy || !sweep || preview} title={t("选择 .k 或 .inp 模型进行参数扫描", "Select a .k or .inp deck for a parameter sweep")}>
      <Grid2X2/>{t("DOE 扫描", "DOE sweep")}</button>
    <div className="grow"/>
    {preview && <strong className="warning">{t("模拟预览", "Simulation demo")}</strong>}
    <button className="ghost hw" onClick={configure} title={badge}>
      <Cpu/><span className="truncate">{badge}</span>
    </button>
    <button className="icon" title="中文 / English" onClick={() => update({lang: settings.lang === "zh" ? "en" : "zh"})}>
      {t("EN", "中")}
    </button>
    <button className="icon" title={t("切换明暗", "Toggle theme")} onClick={() => update({dark: !settings.dark})}>
      {settings.dark ? <Sun/> : <Moon/>}
    </button>
    <button className="icon" title={t("设置", "Settings")} onClick={configure}><Settings2/></button>
  </header>;
}
