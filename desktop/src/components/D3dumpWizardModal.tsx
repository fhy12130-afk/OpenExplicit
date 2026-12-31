import { useState } from "react";
import { FolderOpen, Play } from "lucide-react";
import { bridge, external } from "../api/tauri";
import { useText } from "../locale";
import type { Bridge } from "../types";
import { Modal, PathField } from "./Shared";

export default function D3dumpWizardModal({initial, solver, close, enqueue}: {
  initial: string; solver: string; close: () => void; enqueue: (path: string) => void;
}) {
  const t = useText();
  const [dump, setDump] = useState("");
  const [deck, setDeck] = useState(initial);
  const [exe, setExe] = useState(solver);
  const [psid, setPsid] = useState(0);
  const invalid = !dump || !deck || !Number.isInteger(psid) || psid < 0 || psid > 99999999;
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState("");
  const [result, setResult] = useState<Bridge>();
  async function extract(run: boolean) {
    setError(""); setResult(undefined); setBusy(true);
    try {
      const files = await bridge(dump, deck, exe, run, psid);
      if (run) { enqueue(files.stage); close(); }
      else setResult(files);
    } catch (e) { setError(String(e)); }
    finally { setBusy(false); }
  }
  return <Modal title={t("导入 d3dump / d3full", "Import d3dump / d3full")} close={close} busy={busy}>
    <div className="info stack">
      <p>{t("d3dump 是与 LS-DYNA 版本绑定的专有内存转储。请使用匹配的、已授权的 LS-DYNA 提取状态。", "d3dump is a private, version-locked memory dump. Use the matching licensed LS-DYNA build for extraction.")}</p>
      <code>NCYCLE=1 · *INTERFACE_SPRINGBACK_LSDYNA</code>
      <p>{t("执行一个重启循环并导出 ASCII dynain。OpenExplicit 在 t = 0 加载新阶段。请核对转移的历史量和部件集。", "Run one restart cycle and export ASCII dynain. OpenExplicit starts a new stage at t = 0. Verify transferred histories and part sets.")}</p>
    </div>
    <fieldset className="stack" disabled={busy}>
      <PathField label="d3dump* / d3full*" value={dump} change={setDump}/>
      <PathField label={t("原始模型 .k", "Original model .k")} value={deck} change={setDeck} deck/>
      <PathField label={t("LS-DYNA 可执行文件", "LS-DYNA executable")} value={exe} change={setExe} hint="ls-dyna"/>
      <label className="field">PSID · {t("原模型部件集 ID", "Original part-set ID")}
        <input type="number" min="0" max="99999999" value={psid} onChange={e => setPsid(Number(e.target.value))}/>
      </label>
      <p className="muted">{t("d3full 需要完整模型。MPP 请先导出脚本，核对 MPI 启动参数、内存和 PSID。", "d3full requires the full model. For MPP, export the script and check the MPI launcher, memory and PSID.")}</p>
      <div className="row justify-end">
        <button disabled={invalid} onClick={() => extract(false)}>{t("导出脚本", "Export script")}</button>
        <button disabled={invalid} className="primary" onClick={() => extract(true)}>
          <Play/>{busy ? t("处理中…", "Working…") : t("提取并加入队列", "Extract and queue")}
        </button>
      </div>
    </fieldset>
    {error && <p className="error">{error}</p>}
    {result && <>
      <code className="break-all">{result.script}</code>
      <p>{t("脚本成功生成 dynain 后，导入以下模型。", "After the script produces dynain, import this model.")}</p>
      <code className="break-all">{result.stage}</code>
      <button onClick={() => external("folder", result.directory).catch(e => setError(String(e)))}>
        <FolderOpen/>{t("打开目录", "Reveal folder")}
      </button>
    </>}
  </Modal>;
}
