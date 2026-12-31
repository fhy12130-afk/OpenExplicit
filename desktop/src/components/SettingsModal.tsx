import { useState } from "react";
import { metalLabel, useText } from "../locale";
import { metalGpus } from "../queue";
import type { HardwareInfo, Settings } from "../types";
import { Modal, PathField } from "./Shared";

export default function SettingsModal({settings, save, close, hardware}: {
  settings: Settings; save: (s: Settings) => void; close: () => void; hardware?: HardwareInfo;
}) {
  const [draft, edit] = useState(settings);
  const t = useText();
  return <Modal title={t("工作站设置", "Workstation settings")} close={close}>
    {hardware && <div className="info">
      <b>{hardware.os} · {hardware.arch} · {hardware.cpu_cores} CPU</b>
      <p>CUDA {t("驱动", "driver")} {hardware.cuda_driver_available ? "✓" : "—"} · {t("插件", "plugin")} {hardware.cuda_plugin_loaded ? "✓" : "—"}</p>
      {hardware.gpus?.filter(g => g.backend !== "metal").map(g =>
        <p key={g.index}>#{g.index} {g.name} · SM {g.compute_cap} · {g.vram_free_mb} / {g.vram_total_mb} MiB</p>)}
      {metalGpus(hardware).map(g => <p key={g.index}>#{g.index} {metalLabel(g, t)} · {g.max_threads_per_group} {t("线程/组", "threads/group")}</p>)}
    </div>}
    {(["solver", "paraview", "lsprepost", "lsdyna"] as const).map((key, i) =>
      <PathField key={key} label={["OpenExplicit", "ParaView", "LS-PrePost", "LS-DYNA"][i]} value={draft[key]}
        hint={key === "solver" ? t("自动查找 openexplicit", "Auto-detect openexplicit") : t("可执行文件路径", "Executable path")}
        change={v => edit({...draft, [key]: v})}/>)}
    <label className="field">{t("远程计算主机", "Remote compute host")} · SSH
      <input value={draft.sshHost} placeholder="user@workstation" onChange={e => edit({...draft, sshHost: e.target.value.trim()})}/>
    </label>
    <p className="muted">{t("使用已配置密钥与已知主机的 OpenSSH 别名。远程 PATH 需可启动 openexplicit。", "Use an OpenSSH alias with key authentication, a known host key and openexplicit on the remote PATH.")}</p>
    <div className="row justify-end">
      <button onClick={close}>{t("取消", "Cancel")}</button>
      <button className="primary" onClick={() => save(draft)}>{t("保存并刷新硬件", "Save and refresh hardware")}</button>
    </div>
  </Modal>;
}
