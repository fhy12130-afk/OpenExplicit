import { invoke } from "@tauri-apps/api/core";
import { FileDown, FolderOpen, ListPlus, RotateCcw, X } from "lucide-react";
import { useMemo, useState } from "react";
import { pick, preview } from "../api/tauri";
import { useText } from "../locale";
import { defaultValues, generateTemplate, templates, type Values } from "../templates";
import { Modal } from "./Shared";
import "./template-studio.css";

export default function TemplateStudioModal({close, enqueue}: {
  close: () => void; enqueue: (path: string) => void;
}) {
  const t = useText();
  const [template, select] = useState(templates[0]);
  const [drafts, setDrafts] = useState<Record<string, Values>>({});
  const [root, setRoot] = useState("");
  const [busy, setBusy] = useState(false);
  const [error, fail] = useState("");
  const {slug, fields} = template;
  const defaults = useMemo(() => defaultValues(slug), [slug]);
  const values = drafts[slug] ?? defaults;
  const change = (next: Values) => { fail(""); setDrafts({...drafts, [slug]: next}); };
  const output = useMemo(() => generateTemplate(slug, values), [slug, values]);
  const {deck, extension, nodes, elements, backends, errors} = output;
  // Keep numeric blocks together even when the mesh has 100,000 rows.
  const code = useMemo(() => deck.split(/^(\*.*)$/gm).map((s, i) =>
    i % 2 ? <b key={i}>{s}</b> : s), [deck]);
  const filename = slug + "." + extension;
  const valid = !errors.length && !!deck;
  async function run(action: () => Promise<void>) {
    fail(""); setBusy(true);
    try { await action(); }
    catch (e) { fail(String(e)); }
    finally { setBusy(false); }
  }
  const generate = () => run(async () => {
    if (!valid) return;
    if (preview) {
      const link = document.createElement("a");
      link.href = URL.createObjectURL(new Blob([deck], {type: "text/plain;charset=utf-8"}));
      link.download = filename;
      link.click();
      setTimeout(() => URL.revokeObjectURL(link.href), 1000);
      return;
    }
    const path = await invoke<string>("write_generated_deck", {slug, extension, deck, outputRoot: root || null});
    enqueue(path);
  });
  return <Modal title={t("模板工作室", "Template Studio")} close={close} busy={busy}>
    <fieldset className="template-studio" disabled={busy}>
      <div className="studio-editor stack scroll">
        <div className="row">
          <select aria-label={t("工程模板", "Engineering template")} className="flex-1" value={slug}
            onChange={e => { fail(""); select(templates[e.target.selectedIndex]); }}>
            {templates.map(item => <option key={item.slug} value={item.slug}>{t(...item.title)}</option>)}
          </select>
          <button title={t("还原本模板默认值", "Restore template defaults")} onClick={() => change(defaults)}>
            <RotateCcw/>{t("重置", "Reset")}
          </button>
        </div>
        <div className="studio-fields">
          {fields.filter(f => !f.when || f.when(values)).map(f => {
            const edit = (value: string) => change({...values, [f.key]: value});
            return <label className="field small" key={slug + "-" + f.key}>
              {t(...f.label)}
              {f.options ? <select value={values[f.key]} onChange={e => edit(e.target.value)}>
                {f.options.map(o => <option key={o.value} value={o.value}>{t(...o.label)}</option>)}
              </select> : <input type="number" required value={values[f.key]} min={f.min} max={f.max}
                step={f.step ?? "any"} onChange={e => edit(e.target.value)}/>}
            </label>;
          })}
        </div>
        <p className="info small muted">
          {slug === "rc-column" && t("纯混凝土实体，未单独建模钢筋。", "Concrete solids without discrete reinforcement. ")}
          {slug === "riks" && t("默认参数沿用 M19 教学算例。改变刚度或单位后请核对弧长控制与收敛性。",
            "The M19 example uses teaching values. Check the arc increments and convergence after changing stiffness or units. ")}
          {t("参数为示例，工程应用前请校准材料、载荷和网格。",
            "Calibrate materials, loads and mesh before engineering use.")}
        </p>
      </div>
      <div className="studio-preview">
        <div className="row between">
          <h2>{t("输入卡预览", "Deck preview")}</h2>
          <code>{filename}</code>
        </div>
        {valid ? <>
          <div className="row small muted flex-wrap" aria-live="polite">
            <span>{t("节点", "Nodes")} <b>{nodes.toLocaleString("en")}</b></span>
            <span>{t("单元", "Elements")} <b>{elements.toLocaleString("en")}</b></span>
            <span className="ml-auto">{t("支持", "Supports")} {backends.map(name =>
              <b key={name} className="format-badge">{name === "Metal" ? "Metal FP32" : name}</b>)}</span>
          </div>
          <pre key={filename} className="source scroll" tabIndex={0}>{code}</pre>
        </> : <ul className="error scroll" role="alert">{errors.map((e, i) => <li key={i}>{e}</li>)}</ul>}
      </div>
      <div className="studio-footer row between">
        {preview ? <p className="small muted">
          {t("浏览器可下载输入卡。请在桌面端加入队列并自动预检。",
            "Download the deck here. Use Desktop for queueing and automatic preflight.")}
        </p> : <div className="flex-1">
          <div className="row">
            <button onClick={() => run(async () => {
              const [path] = await pick("folder");
              if (path) setRoot(path);
            })}><FolderOpen/>{t("选择目录", "Choose folder")}</button>
            <code className="truncate" title={root}>{root || "Runs/Templates"}/{slug}-&lt;{t("时间戳", "timestamp")}&gt;/</code>
            {root && <button className="icon" title={t("使用默认目录", "Use default folder")} onClick={() => setRoot("")}><X/></button>}
          </div>
          <p className="small muted">{t("入队后自动预检关键字和网格质量。", "Queueing starts keyword and mesh quality checks.")}</p>
        </div>}
        <button className="primary" disabled={!valid || busy} onClick={generate}>
          {preview ? <><FileDown/>{t("下载输入卡", "Download deck")}</>
            : <><ListPlus/>{t("生成并加入队列", "Generate & Add to Queue")}</>}
        </button>
      </div>
    </fieldset>
    {error && <p className="error" role="alert">{error}</p>}
  </Modal>;
}
