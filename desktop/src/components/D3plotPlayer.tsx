import { invoke } from "@tauri-apps/api/core";
import { Pause, Play } from "lucide-react";
import { useEffect, useMemo, useState } from "react";
import { useText } from "../locale";
import { modeGain, type Vec } from "../preview";
import type { Lang } from "../types";
import { defaults, MeshCanvas, type Preview, type PreviewOptions } from "./VtuCanvas3D";

interface Info {
  word_size: number;
  is_eigen: boolean;
  is_arc_length: boolean;
  is_buckling: boolean | null;
  title: string;
  frame_count: number;
  times: number[];
  bbox_center: Vec;
  bbox_diameter: number;
}

export default function D3plotPlayer({path, lang}: {path: string; lang: Lang}) {
  const t = useText();
  const [info, setInfo] = useState<Info>();
  const [options, configure] = useState(defaults);
  const [loaded, setLoaded] = useState<{frame: Preview; index: number; options: PreviewOptions}>();
  const [error, fail] = useState("");
  const [index, seek] = useState(0);
  const [playing, play] = useState(false);
  const [speed, setSpeed] = useState(1);
  const [phase, setPhase] = useState(.25);
  const [amplitude, setAmplitude] = useState(5);
  const camera = useMemo(() => info && ({center: info.bbox_center, diameter: info.bbox_diameter || 1}), [info]);

  useEffect(() => {
    let active = true;
    invoke<Info>("inspect_d3plot", {path}).then(data => {
      if (active) setInfo(data);
    }, e => { if (active) fail(String(e)); });
    return () => { active = false; };
  }, [path]);

  useEffect(() => {
    if (!info?.frame_count || (loaded?.index === index && loaded.options === options)) return;
    let active = true;
    // Coalesce scrubbing. Fetch each mode once at unit amplitude and oscillate
    // its sampled vertices locally, without streaming the mesh at display rate.
    const timer = setTimeout(() => {
      invoke<Preview>("read_d3plot_frame", {path, frameIndex: index, priorityElements: [], ...options,
        eigenScale: info.is_eigen ? 1 : null}).then(frame => {
        if (active) setLoaded({frame, index, options});
      }, e => { if (active) { play(false); fail(String(e)); } });
    }, playing ? 0 : 25);
    return () => { active = false; clearTimeout(timer); };
  }, [path, info, index, loaded, playing, options]);

  useEffect(() => {
    if (!playing || !info || loaded?.index !== index || loaded.options !== options) return;
    if (!info.is_eigen) {
      // Backpressure keeps the timestamp tied to the displayed state and
      // prevents concurrent frame reads on large models.
      const timer = setTimeout(() => seek((index + 1) % info.frame_count), 100 / speed);
      return () => clearTimeout(timer);
    }
    let last = performance.now(), id: number;
    function tick(now: number) {
      const step = (now - last) / 1000 * speed;
      last = now;
      setPhase(p => (p + step) % 1);
      id = requestAnimationFrame(tick);
    }
    id = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(id);
  }, [playing, speed, info, index, loaded, options]);

  if (error) return <div className="preview-empty error" role="alert">{error}</div>;
  if (!info || !loaded) return <div className="preview-empty muted">{info && !info.frame_count
    ? t("尚无完整帧，请刷新", "No complete frames yet. Refresh to reindex.")
    : t("正在读取网格和时间轴…", "Reading mesh and timeline…")}</div>;

  const eigen = info.is_eigen;
  const label = eigen ? t("振型", "Mode") : t("帧", "Frame");
  const time = Number(info.times[loaded.index].toPrecision(9));
  const axis = info.is_arc_length ? t("累计弧长", "Arc length") + " = " + time
    : !eigen ? "t = " + time + " s" : info.is_buckling === null ? "f / λ = " + time
    : info.is_buckling ? "λ = " + time : "f = " + time + " Hz";
  return <div className="plot-player">
    <section className="card plot-transport">
      <div className="row">
        <b className="truncate" title={info.title}>{info.title || (eigen ? "d3eigv" : "d3plot")}</b>
        <span className="format-badge ml-auto">{info.word_size === 8 ? "DP" : "SP"}</span>
      </div>
      <div className="row flex-wrap">
        <button className="primary" disabled={!eigen && info.frame_count < 2}
          onClick={() => play(!playing)}>{playing ? <><Pause/>{t("暂停","Pause")}</> : <><Play/>{t("播放","Play")}</>}</button>
        <span className="mono">{label} {loaded.index + 1} / {info.frame_count} · {axis}</span>
        <select className="ml-auto" aria-label={t("播放速度","Playback speed")} value={speed} onChange={e => setSpeed(+e.target.value)}>
          {[.25,.5,1,2].map(s => <option key={s} value={s}>{s}×</option>)}
        </select>
      </div>
      <input type="range" aria-label={label} min={1} max={info.frame_count} value={index+1}
        onChange={e => { if (!eigen) play(false); seek(+e.target.value-1); setPhase(.25); }}/>
      {eigen && <label className="row warning small" title={t("D 为初始包围盒对角线","D is the initial bounding box diagonal")}>
        {t("归一化振型","Normalized Mode")} · {t("峰值振幅","Peak travel")}
        <input type="range" min={0} max={30} step={0.5} value={amplitude} onChange={e => setAmplitude(+e.target.value)}/>
        <span className="mono">{amplitude}% D</span>
      </label>}
    </section>
    <MeshCanvas lang={lang} frame={loaded.frame} camera={camera} configure={configure}
      gain={eigen ? modeGain(phase, amplitude, info.bbox_diameter, loaded.frame.ranges[2][1]) : 1}/>
  </div>;
}
