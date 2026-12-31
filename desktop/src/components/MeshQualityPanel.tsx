import { AlertTriangle, Boxes, ChevronRight, ScanSearch } from "lucide-react";
import { useState } from "react";
import { useText } from "../locale";
import type { Lang, MeshInspection, QualityState } from "../types";
import { Modal } from "./Shared";
import VtuCanvas3D from "./VtuCanvas3D";

const scalar = (n: number) => Number(n.toPrecision(4)).toString();
const seconds = (n: number) => n.toExponential(3);
const factor = (n: number) => n > 0 ? scalar(n) + "×" : "—";

function Report({inspection, lang}: {inspection: MeshInspection; lang: Lang}) {
  const t = useText();
  const [preview, show] = useState<{elements: number[]; focus?: number}>();
  const {report: r, initial_vtu} = inspection;
  const rows = r.top_cfl_bottlenecks;
  const open = (eid?: number) => show({elements: eid === undefined ? rows.map(row => row.eid) : [eid], focus: eid});
  return <details className="quality card" open>
    <summary className="row">
      <ChevronRight className="chevron"/><b>{t("体检报告", "Inspection report")}</b>
      <span className={"ml-auto " + (r.inverted_count ? "error" : "good")}>
        {t("翻转或退化", "Inverted or degenerate")} · {r.inverted_count.toLocaleString()}
      </span>
    </summary>
    <div className="stack">
      {!!r.inverted_count && <p className="banner error row" role="alert">
        <AlertTriangle/>{t("存在翻转或退化单元。请先修复网格，再评估时间步。",
          "Repair inverted or degenerate cells before using these time steps.")}
      </p>}
      {r.wave_speed_source === "reference_steel" && <p className="info warning small">
        {t("按参考钢材估算。选择 Gmsh 配置后，重新体检可使用模型材料。",
          "Estimates use reference steel. Select a Gmsh configuration and inspect again for model materials.")}
      </p>}
      <div className="row flex-wrap small muted">
        <span>{r.total_elements.toLocaleString()} {t("可变形单元", "deformable cells")}</span>
        <span>J &lt; 0.2 · {r.poor_jacobian_count.toLocaleString()}</span>
        <span>{t("长宽比", "Aspect")} &gt; 10 · {r.high_aspect_count.toLocaleString()}</span>
      </div>
      <div className="stats">
        <div><span>{t("最小步长", "Min Δt")} (s)</span><b>{seconds(r.min_dt_s)}</b></div>
        <div><span>{t("中位步长", "Median Δt")} (s)</span><b>{seconds(r.median_dt_s)}</b></div>
        <div><span>{t("减速倍数", "Slowdown")}</span><b>{factor(r.cfl_ratio_median_to_min)}</b></div>
      </div>
      {!!r.dt2ms_recommendations.length && <>
        <b>{t("质量缩放建议", "Mass scaling estimates")} · DT2MS</b>
        <div className="mass-cards">
          {r.dt2ms_recommendations.map(d => <div key={d.mass_budget_pct} className="info small">
            <div className="row between"><span>{d.mass_budget_pct}% {t("增重上限", "budget")}</span>
              <b className="good" title={t("预计加速比", "Predicted speedup")}>{factor(d.predicted_speedup)}</b></div>
            <code>{seconds(d.recommended_dt2ms_s)} s</code>
            <div className="muted">{t("增重", "Added")} {scalar(d.actual_added_mass_pct)}% · {d.scaled_element_count.toLocaleString()} {t("单元", "cells")}</div>
          </div>)}
        </div>
      </>}
      <div className="row between flex-wrap">
        <b>{t("CFL 瓶颈单元", "CFL bottlenecks")} · Top 10</b>
        <button disabled={!rows.length} onClick={() => open()}><Boxes/>{t("在 3D 中高亮标红", "Highlight in 3D")}</button>
      </div>
      {rows.length ? <div className="scroll">
        <table>
          <thead><tr>
            <th>#</th><th>EID</th><th>{t("类型", "Type")}</th><th>Δt CFL (s)</th>
            <th>{t("最小雅可比", "Min Jacobian")}</th><th>{t("长宽比", "Aspect ratio")}</th><th>{t("减速", "Slowdown")}</th>
          </tr></thead>
          <tbody>{rows.map(b => <tr key={b.rank} onClick={() => open(b.eid)} title={"EID " + b.eid + " · Part " + b.part_id}>
            <td>{b.rank}</td>
            <td><button className="ghost" aria-label={t("高亮单元 ", "Highlight element ") + b.eid}>{b.eid}</button></td>
            <td>{b.kind}</td><td>{seconds(b.dt_cfl_s)}</td>
            <td className={b.min_jacobian <= 0 ? "error" : b.min_jacobian < 0.2 ? "warning" : ""}>{scalar(b.min_jacobian)}</td>
            <td className={b.aspect_ratio > 10 ? "warning" : ""}>{scalar(b.aspect_ratio)}</td>
            <td>{factor(b.slowdown_vs_median)}</td>
          </tr>)}</tbody>
        </table>
      </div> : <p className="muted">{t("没有正的 CFL 时间步。", "No positive CFL time steps.")}</p>}
    </div>
    {preview && <Modal title={t("CFL 瓶颈单元", "CFL bottlenecks")
      + (preview.focus === undefined ? " · Top " + rows.length : " · EID " + preview.focus)} close={() => show(undefined)}>
      <div className="quality-preview">
        <VtuCanvas3D path={initial_vtu} lang={lang} highlightElements={preview.elements} focusElement={preview.focus}/>
      </div>
    </Modal>}
  </details>;
}

export default function MeshQualityPanel({quality, disabled, inspect, lang}: {
  quality?: QualityState; disabled: boolean; inspect: () => void; lang: Lang;
}) {
  const t = useText();
  const pending = quality?.status === "loading";
  return <>
    <button disabled={disabled || pending} onClick={inspect} aria-busy={pending}>
      <ScanSearch/>{pending ? t("正在检查网格…", "Inspecting…") : t("网格质量与 CFL 体检", "Mesh Quality & CFL")}
    </button>
    {quality?.status === "error" && <p role="alert" className="banner error">{quality.message}</p>}
    {quality?.status === "ready" && <Report inspection={quality.result} lang={lang}/>}
  </>;
}
