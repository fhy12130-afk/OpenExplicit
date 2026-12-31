import { FolderOpen, X } from "lucide-react";
import { useEffect, useRef, useState, type ReactNode } from "react";
import { pick } from "../api/tauri";
import { statuses, useText } from "../locale";
import type { Job } from "../types";

export function StatusBadge({job}: {job: Job}) {
  const t = useText();
  return <span className={"badge " + job.status}>{t(...statuses[job.status])}</span>;
}
export function Modal({title, children, close, busy = false}: {
  title: string; children: ReactNode; close: () => void; busy?: boolean;
}) {
  const dialog = useRef<HTMLDialogElement>(null);
  const t = useText();
  useEffect(() => {
    const node = dialog.current!;
    node.showModal();
    return () => node.close();
  }, []);
  return <dialog ref={dialog} aria-label={title} onCancel={e => {e.preventDefault(); if (!busy) close();}}>
    <header className="row between"><h2>{title}</h2>
      <button disabled={busy} className="icon" title={t("关闭", "Close")} onClick={close}><X/></button>
    </header>
    <div className="stack modal-body">{children}</div>
  </dialog>;
}

export function PathField({label, value, change, hint = "", deck = false}: {
  label: string; value: string; change: (path: string) => void; hint?: string; deck?: boolean;
}) {
  const [error, setError] = useState("");
  const t = useText();
  return <div>
    <label className="field"><span>{label}</span>
      <span className="row">
        <input className="flex-1 mono" value={value} onChange={e => change(e.target.value)} placeholder={hint}/>
        <button type="button" title={t("选择文件", "Browse file")} onClick={async () => {
          try {
            setError("");
            const [file] = await pick(deck ? "deck" : "file");
            if (file) change(file);
          } catch (err) { setError(String(err)); }
        }}><FolderOpen/></button>
      </span>
    </label>
    {error && <p className="error">{error}</p>}
  </div>;
}
