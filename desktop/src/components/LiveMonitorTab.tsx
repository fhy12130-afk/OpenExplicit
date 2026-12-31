import { Camera, Download, FileOutput, Pause, Play, Square } from "lucide-react";
import { useEffect, useRef, useState } from "react";
import uPlot from "uplot";
import { Modal } from "./Shared";
import { cancel, sense } from "../api/tauri";
import { useText } from "../locale";
import { busy, type IpcEvent, type Job, type Sense } from "../types";

const plots = [
  [["ke_j", "KE", "#0ba7cc"], ["ie_j", "IE", "#eb9b35"], ["te_j", "Total", "#957af4"]],
  [["dt_s", "dt", "#13a888"]],
  [["eroded_solids", "eroded_solids", "#ec7763"]],
  [["ns_per_elem_cycle", "ns/elem-cycle", "#5989f9"]],
] as const;

const format = (v: number | null | undefined) => v == null ? "—" : String(Number(v.toPrecision(5)));

function Chart({events, sync, index, title, dark}: {
  events: IpcEvent[]; sync: string; index: number; title: string; dark: boolean;
}) {
  const host = useRef<HTMLDivElement>(null);
  const plot = useRef<uPlot | null>(null);
  const channels = plots[index];
  useEffect(() => {
    const node = host.current!;
    const style = getComputedStyle(node);
    const axis = {
      stroke: style.getPropertyValue("--muted").trim(),
      grid: {stroke: style.getPropertyValue("--line").trim()},
      ticks: {show: false},
    };
    const chart = new uPlot({
      width: node.clientWidth, height: 195,
      scales: {x: {time: false}},
      axes: [{...axis, size: 24}, {...axis, size: 75, values: (_: uPlot, values: (number | null)[]) => values.map(format)}],
      cursor: {sync: {key: sync}, drag: {setScale: false}},
      series: [{label: "Step"}, ...channels.map(([,label,stroke]) => ({
        label, stroke, width: 1.8, points: {show: false},
        value: (_: uPlot, v?: number | null) => format(v),
      }))],
    }, undefined, node);
    plot.current = chart;
    const resize = new ResizeObserver(() => {
      if (node.clientWidth) chart.setSize({width: node.clientWidth, height: 195});
    });
    resize.observe(node);
    return () => { resize.disconnect(); chart.destroy(); plot.current = null; };
  }, [channels, sync, dark]);
  useEffect(() => {
    // init / sense_switch / done may refer to the same step. uPlot needs unique x values.
    const rows = events.filter((e, i) => e.step !== events[i+1]?.step);
    const data: uPlot.AlignedData = [rows.map(e => e.step), ...channels.map(([key]) => rows.map(e => e[key]))];
    plot.current?.setData(data);
  }, [events, channels, sync, dark]);
  return <div className="card chart">
    <b>{title}</b>
    <div ref={host}/>
  </div>;
}

export default function LiveMonitorTab({job, dark}: {job: Job; dark: boolean}) {
  const t = useText();
  const [pending, setPending] = useState(false);
  const [confirmKill, setConfirmKill] = useState(false);
  const [error, setError] = useState("");
  const e = job.events.at(-1);
  const paused = job.status === "paused";
  async function send(token: Sense | "kill") {
    setError("");
    setPending(true);
    try {
      if (token === "kill") await cancel(job.id);
      else await sense(job.id, token);
    } catch (e) { setError(String(e)); }
    finally { setPending(false); }
  }
  return <div className="scroll stack pane">
    <div className="row between">
      <h2>Sense Switch</h2>
      {busy(job) && job.config.backend !== "ssh" && <button className="ghost danger" onClick={() => setConfirmKill(true)}>{t("强制结束", "Force quit")}</button>}
    </div>
    <fieldset className="controls row" disabled={!busy(job) || pending}>
      <button onClick={() => send(paused ? "resume" : "pause")}>
        {paused ? <><Play/>{t("继续", "Resume")}</> : <><Pause/>{t("暂停", "Pause")}</>}
      </button>
      <button onClick={() => send("sw1")}><Download/>sw1 · {t("保存检查点", "Checkpoint")}</button>
      <button onClick={() => send("sw2")}><Camera/>sw2 · {t("输出 1× 帧", "1× frame")}</button>
      <button onClick={() => send("sw3")}><FileOutput/>sw3 · {t("LS-DYNA 重启包", "LS-DYNA restart")}</button>
      <button className="danger" onClick={() => send("stop")}><Square/>{t("安全停止", "Graceful stop")}</button>
    </fieldset>
    {confirmKill && busy(job) && <Modal title={t("强制结束求解器", "Terminate solver")} close={() => setConfirmKill(false)}>
      <p>{t("未写出的数据将丢失，正在写入的文件可能不完整。", "Unwritten data will be lost. Files being written may be incomplete.")}</p>
      <div className="row justify-end">
        <button onClick={() => setConfirmKill(false)}>{t("取消", "Cancel")}</button>
        <button className="danger" onClick={() => { setConfirmKill(false); void send("kill"); }}>{t("强制结束", "Force quit")}</button>
      </div>
    </Modal>}
    {e?.sense_switch && <p className="mono good">{t("已执行", "Acknowledged")} · {e.sense_switch} · {e.step}</p>}
    {error && <p className="error">{error}</p>}
    <div className="stats">
      <div><span>{t("当前步", "Step")}</span><b>{e?.step ?? "—"}</b></div>
      <div><span>{t("物理时间", "Time")} (s)</span><b>{format(e?.time_s)}</b></div>
      <div><span>{t("总能量", "Total energy")} (J)</span><b>{format(e?.te_j)}</b></div>
    </div>
    {e ? <div className="charts">
      {[t("能量", "Energy") + " (J)", t("时间步长", "Time step") + " (s)", t("侵蚀实体数", "Eroded solids"), t("单元循环耗时", "Cost per cycle")]
        .map((label, i) => <Chart key={i} index={i} events={job.events} title={label} sync={job.id} dark={dark}/>)}
    </div> : <p className="muted">{t("等待求解器遥测数据…", "Waiting for solver telemetry…")}</p>}
  </div>;
}
