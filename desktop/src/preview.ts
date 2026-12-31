export type Vec = [number, number, number];
type Range = [number, number];

export function colorbar(data: Range, min: string, max: string) {
  const lo = min.trim() ? Number(min) : data[0];
  const hi = max.trim() ? Number(max) : data[1];
  const manual = !!(min.trim() || max.trim());
  const invalid = manual && (!Number.isFinite(lo) || !Number.isFinite(hi) || lo >= hi);
  const display: Range = manual && !invalid ? [lo, hi] : data;
  // Use round-trippable numbers for the disclosure, even when legend ticks are rounded.
  const label = manual && !invalid
    ? `Clamped [${lo}, ${hi}] · True data [${data[0]}, ${data[1]}]` : "";
  return {display, invalid, label};
}

// A physical frame has no mode reference, and always passes through unchanged.
export function position(point: Vec, reference: Vec | undefined, gain: number): Vec {
  if (!reference) return point;
  return [
    reference[0] + (point[0] - reference[0]) * gain,
    reference[1] + (point[1] - reference[1]) * gain,
    reference[2] + (point[2] - reference[2]) * gain,
  ];
}

// The solver normalizes modal mass (or stiffness). Scale by the maximum
// translational amplitude over ALL nodes so the slider specifies peak travel.
export function modeGain(phase: number, percent: number, diameter: number, peak: number) {
  return peak > 0 ? Math.sin(2 * Math.PI * phase) * percent / 100 * diameter / peak : 0;
}

// A numbered state file has no geometry. Always inspect its root instead.
export function plotRoot(path: string) {
  return /(?:^|[\\/])d3(?:plot|eigv)(?:\d{2,})?$/i.test(path)
    ? path.replace(/\d+$/, "") : undefined;
}
