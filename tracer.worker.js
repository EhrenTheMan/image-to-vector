/* tracer.worker.js — runs the tracer off the main thread. */
/* global TracerCore, importScripts */
"use strict";

importScripts("tracer-core.js");

self.onmessage = function (e) {
  const data = e.data;
  if (!data || data.type !== "trace") return;

  function report(stage, fraction) {
    self.postMessage({ type: "progress", stage: stage, fraction: fraction });
  }

  try {
    const useColor = data.options && data.options.colorMode === "logo-color";
    const result = useColor
      ? TracerCore.traceColor(data.rgba, data.width, data.height, data.options, report)
      : TracerCore.trace(data.gray, data.width, data.height, data.options, report);

    self.postMessage(
      {
        type: "done",
        svg: result.svg,
        paths: result.paths,
        segments: result.segments,
        componentCount: result.componentCount,
        contourCount: result.contourCount,
        layerCount: result.layerCount || 0,
        quantizedColors: result.quantizedColors || 0,
        threshold: result.threshold,
        foregroundDark: result.foregroundDark,
        stats: result.stats,
        mask: result.mask.buffer,
        rendered: result.rendered.buffer,
        width: data.width,
        height: data.height
      },
      [result.mask.buffer, result.rendered.buffer]
    );
  } catch (err) {
    self.postMessage({ type: "error", message: err && err.message ? err.message : String(err) });
  }
};
