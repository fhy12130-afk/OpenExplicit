import { Copy, Search } from "lucide-react";
import { useEffect, useRef, useState } from "react";
import { useText } from "../locale";

export default function ConsoleLogTab({logs}: {logs: string[]}) {
  const t = useText();
  const [query, filter] = useState("");
  const [follow, setFollow] = useState(true);
  const [message, setMessage] = useState("");
  const pane = useRef<HTMLPreElement>(null);
  const visible = logs.filter(line => line.toLowerCase().includes(query.toLowerCase()));
  useEffect(() => {
    if (pane.current && follow) pane.current.scrollTop = pane.current.scrollHeight;
  }, [logs, follow, query]);
  async function copy() {
    const text = visible.join("\n");
    try {
      await navigator.clipboard.writeText(text);
      setMessage(t("已复制", "Copied"));
    } catch {
      const input = document.createElement("textarea");
      input.value = text; document.body.append(input); input.select();
      setMessage(document.execCommand("copy") ? t("已复制", "Copied") : t("复制失败", "Copy failed"));
      input.remove();
    }
  }
  return <div className="pane console">
    <div className="row">
      <Search/><input type="search" className="grow" placeholder={t("筛选日志", "Filter logs")} value={query} onChange={e => filter(e.target.value)}/>
      <span className="mono muted">{visible.length} / {logs.length}</span>
      <label className="row"><input type="checkbox" checked={follow} onChange={e => setFollow(e.target.checked)}/>{t("跟随", "Follow")}</label>
      <button disabled={!visible.length} onClick={copy}><Copy/>{t("复制", "Copy")}</button>
    </div>
    <div className="muted row between small"><span>{t("保留最近 3,000 行", "Last 3,000 lines")} · stdout / stderr / IPC</span>{message}</div>
    <pre className="scroll" ref={pane}>{visible.length ? visible.map((line, i) =>
      <div key={i} className={line.startsWith("[stderr]") ? "warning" : ""}>{line}</div>) : t("暂无匹配日志", "No matching lines")}</pre>
  </div>;
}
