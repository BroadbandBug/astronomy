/**
 * Shared 1080p dark-observatory Canvas 2D motion-graphics engine
 * for exploratory astronomy explainer videos.
 * Zero external runtime dependencies; deterministic renderAt(t).
 */
(function (global) {
  "use strict";

  const W = 1920;
  const H = 1080;
  const FPS = 30;

  const FONT_SANS = "'Segoe UI', 'Inter', system-ui, -apple-system, 'Helvetica Neue', Arial, sans-serif";
  const FONT_MONO = "'Cascadia Mono', 'JetBrains Mono', Consolas, 'SFMono-Regular', monospace";

  const COLORS = {
    bg0: "#060A14",
    bg1: "#0C1426",
    bgCard: "rgba(13, 21, 38, 0.84)",
    bgCardSoft: "rgba(15, 23, 42, 0.68)",
    border: "rgba(148, 163, 184, 0.22)",
    grid: "rgba(148, 163, 184, 0.13)",
    axis: "rgba(203, 213, 225, 0.45)",
    ink: "#F8FAFC",
    inkSoft: "#CBD5E1",
    inkMuted: "#94A3B8",
    inkDim: "#64748B",
    cyan: "#38BDF8",
    emerald: "#10B981",
    teal: "#2DD4BF",
    gold: "#F59E0B",
    amber: "#FB923C",
    coral: "#F97316",
    red: "#EF4444",
    rose: "#FB7185",
    violet: "#A78BFA",
    indigo: "#818CF8",
    blue: "#60A5FA",
  };

  // ---------- Math & Easing ----------
  const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
  const clamp01 = (v) => clamp(v, 0, 1);
  const lerp = (a, b, t) => a + (b - a) * t;
  const invLerp = (a, b, v) => (b === a ? 0 : (v - a) / (b - a));
  const subP = (t, t0, t1) => clamp01((t - t0) / Math.max(1e-6, t1 - t0));

  const smoothstep = (x) => {
    const c = clamp01(x);
    return c * c * (3 - 2 * c);
  };
  const easeOutCubic = (x) => 1 - Math.pow(1 - clamp01(x), 3);
  const easeInCubic = (x) => Math.pow(clamp01(x), 3);
  const easeInOutCubic = (x) => {
    const c = clamp01(x);
    return c < 0.5 ? 4 * c * c * c : 1 - Math.pow(-2 * c + 2, 3) / 2;
  };
  const easeOutQuart = (x) => 1 - Math.pow(1 - clamp01(x), 4);
  const easeOutBack = (x) => {
    const c = clamp01(x);
    const c1 = 1.45;
    const c3 = c1 + 1;
    return 1 + c3 * Math.pow(c - 1, 3) + c1 * Math.pow(c - 1, 2);
  };

  function sceneAlpha(t, t0, t1, fadeIn = 0.55, fadeOut = 0.45) {
    if (t < t0 || t > t1) return 0;
    const aIn = t0 === 0 ? 1 : easeOutCubic(subP(t, t0, t0 + fadeIn));
    const aOut = easeOutCubic(1 - subP(t, t1 - fadeOut, t1));
    return Math.min(aIn, aOut);
  }

  // Deterministic PRNG (Mulberry32)
  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0;
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  const _starCache = new Map();
  function getStarfield(seed = 42, count = 170) {
    const key = `${seed}_${count}`;
    if (_starCache.has(key)) return _starCache.get(key);
    const rng = mulberry32(seed);
    const stars = [];
    for (let i = 0; i < count; i++) {
      stars.push({
        x: rng() * W,
        y: rng() * H,
        r: 0.55 + Math.pow(rng(), 2.4) * 1.9,
        baseA: 0.12 + rng() * 0.48,
        speed: 0.35 + rng() * 1.1,
        phase: rng() * Math.PI * 2,
        drift: 0.8 + rng() * 2.4,
        tint: rng() < 0.18 ? "#BAE6FD" : rng() < 0.32 ? "#FDE68A" : "#E2E8F0",
      });
    }
    _starCache.set(key, stars);
    return stars;
  }

  function hexToRgba(hex, alpha) {
    if (hex.startsWith("rgba") || hex.startsWith("rgb")) return hex;
    const h = hex.replace("#", "");
    const n = parseInt(h, 16);
    const r = (n >> 16) & 255;
    const g = (n >> 8) & 255;
    const b = n & 255;
    return `rgba(${r},${g},${b},${alpha})`;
  }

  // ---------- Space Backdrop ----------
  function drawSpaceBackdrop(ctx, t, accentHex, seed = 42) {
    const g = ctx.createRadialGradient(W * 0.5, H * 0.44, 60, W * 0.5, H * 0.5, W * 0.72);
    g.addColorStop(0, "#0E182D");
    g.addColorStop(0.55, "#090F1E");
    g.addColorStop(1, "#050810");
    ctx.fillStyle = g;
    ctx.fillRect(0, 0, W, H);

    // Subtle colored observatory glow wash
    const g2 = ctx.createRadialGradient(W * 0.78, H * 0.22, 10, W * 0.78, H * 0.22, 760);
    g2.addColorStop(0, hexToRgba(accentHex, 0.085));
    g2.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = g2;
    ctx.fillRect(0, 0, W, H);

    const g3 = ctx.createRadialGradient(W * 0.18, H * 0.82, 10, W * 0.18, H * 0.82, 680);
    g3.addColorStop(0, hexToRgba(accentHex, 0.055));
    g3.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = g3;
    ctx.fillRect(0, 0, W, H);

    // Subtle starfield
    const stars = getStarfield(seed, 170);
    for (let i = 0; i < stars.length; i++) {
      const s = stars[i];
      const sx = ((s.x - t * s.drift) % W + W) % W;
      const sy = s.y;
      const a = s.baseA * (0.68 + 0.32 * Math.sin(t * s.speed + s.phase));
      ctx.fillStyle = hexToRgba(s.tint, a);
      ctx.beginPath();
      ctx.arc(sx, sy, s.r, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  // ---------- Shapes & Cards ----------
  function roundRectPath(ctx, x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rr, y);
    ctx.arcTo(x + w, y, x + w, y + h, rr);
    ctx.arcTo(x + w, y + h, x, y + h, rr);
    ctx.arcTo(x, y + h, x, y, rr);
    ctx.arcTo(x, y, x + w, y, rr);
    ctx.closePath();
  }

  function drawGlassCard(ctx, x, y, w, h, opts = {}) {
    const {
      r = 16,
      fill = COLORS.bgCard,
      border = COLORS.border,
      accent = null,
      accentSide = "top",
      lineWidth = 1.5,
      shadow = true,
    } = opts;

    ctx.save();
    if (shadow) {
      ctx.shadowColor = "rgba(0, 0, 0, 0.42)";
      ctx.shadowBlur = 24;
      ctx.shadowOffsetY = 8;
    }
    roundRectPath(ctx, x, y, w, h, r);
    ctx.fillStyle = fill;
    ctx.fill();
    ctx.shadowColor = "transparent";
    ctx.shadowBlur = 0;
    ctx.shadowOffsetY = 0;

    ctx.strokeStyle = accent ? hexToRgba(accent, 0.38) : border;
    ctx.lineWidth = lineWidth;
    ctx.stroke();

    if (accent && accentSide === "left") {
      ctx.save();
      roundRectPath(ctx, x, y, w, h, r);
      ctx.clip();
      ctx.fillStyle = accent;
      ctx.fillRect(x, y, 5, h);
      ctx.restore();
    } else if (accent && accentSide === "top") {
      ctx.save();
      roundRectPath(ctx, x, y, w, h, r);
      ctx.clip();
      ctx.fillStyle = accent;
      ctx.fillRect(x, y, w, 4);
      ctx.restore();
    }
    ctx.restore();
  }

  function drawPill(ctx, x, y, text, opts = {}) {
    const {
      font = `700 15px ${FONT_SANS}`,
      bg = "rgba(56, 189, 248, 0.14)",
      border = "rgba(56, 189, 248, 0.45)",
      color = COLORS.cyan,
      padX = 16,
      h = 34,
      align = "left",
    } = opts;
    ctx.save();
    ctx.font = font;
    const tw = ctx.measureText(text).width;
    const pw = tw + padX * 2;
    let px = x;
    if (align === "center") px = x - pw / 2;
    else if (align === "right") px = x - pw;
    roundRectPath(ctx, px, y, pw, h, h / 2);
    ctx.fillStyle = bg;
    ctx.fill();
    ctx.strokeStyle = border;
    ctx.lineWidth = 1.25;
    ctx.stroke();
    ctx.fillStyle = color;
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    ctx.fillText(text, px + padX, y + h / 2 + 0.5);
    ctx.restore();
    return pw;
  }

  // ---------- Rich Text (subscripts, superscripts, bold, italic, tilde) ----------
  function measureRichParts(ctx, parts, baseSize, baseWeight, baseFamily) {
    let total = 0;
    for (const part of parts) {
      if (typeof part === "string") {
        ctx.font = `${baseWeight} ${baseSize}px ${baseFamily}`;
        total += ctx.measureText(part).width;
      } else if (part.sub || part.sup) {
        const s = Math.round(baseSize * 0.68);
        ctx.font = `${part.weight || baseWeight} ${s}px ${part.mono ? FONT_MONO : baseFamily}`;
        total += ctx.measureText(part.sub || part.sup).width;
      } else if (part.tilde) {
        const st = part.italic ? "italic " : "";
        ctx.font = `${st}${part.weight || baseWeight} ${baseSize}px ${baseFamily}`;
        total += ctx.measureText(part.tilde).width;
      } else {
        const st = part.i || part.italic ? "italic " : "";
        const wt = part.b ? "700" : part.weight || baseWeight;
        const fam = part.mono ? FONT_MONO : baseFamily;
        const sz = part.size || baseSize;
        ctx.font = `${st}${wt} ${sz}px ${fam}`;
        total += ctx.measureText(part.t || part.b || part.i || "").width;
      }
    }
    return total;
  }

  function drawRichLine(ctx, parts, x, y, opts = {}) {
    const {
      size = 26,
      weight = "400",
      family = FONT_SANS,
      color = COLORS.ink,
      align = "left",
      baseline = "alphabetic",
    } = opts;
    ctx.save();
    const totalW = measureRichParts(ctx, parts, size, weight, family);
    let cx = x;
    if (align === "center") cx = x - totalW / 2;
    else if (align === "right") cx = x - totalW;

    ctx.textAlign = "left";
    ctx.textBaseline = baseline;
    for (const part of parts) {
      if (typeof part === "string") {
        ctx.font = `${weight} ${size}px ${family}`;
        ctx.fillStyle = color;
        ctx.fillText(part, cx, y);
        cx += ctx.measureText(part).width;
      } else if (part.sub) {
        const s = Math.round(size * 0.68);
        ctx.font = `${part.weight || weight} ${s}px ${part.mono ? FONT_MONO : family}`;
        ctx.fillStyle = part.color || color;
        ctx.fillText(part.sub, cx, y + size * 0.24);
        cx += ctx.measureText(part.sub).width;
      } else if (part.sup) {
        const s = Math.round(size * 0.68);
        ctx.font = `${part.weight || weight} ${s}px ${part.mono ? FONT_MONO : family}`;
        ctx.fillStyle = part.color || color;
        ctx.fillText(part.sup, cx, y - size * 0.36);
        cx += ctx.measureText(part.sup).width;
      } else if (part.tilde) {
        const st = part.italic ? "italic " : "";
        const wt = part.weight || weight;
        ctx.font = `${st}${wt} ${size}px ${family}`;
        ctx.fillStyle = part.color || color;
        ctx.fillText(part.tilde, cx, y);
        const w = ctx.measureText(part.tilde).width;
        // Draw crisp vector tilde over character
        const ty = y - size * 0.66;
        ctx.strokeStyle = part.color || color;
        ctx.lineWidth = Math.max(1.4, size * 0.075);
        ctx.lineCap = "round";
        ctx.beginPath();
        ctx.moveTo(cx + w * 0.12, ty + size * 0.04);
        ctx.bezierCurveTo(
          cx + w * 0.35, ty - size * 0.12,
          cx + w * 0.65, ty + size * 0.16,
          cx + w * 0.92, ty - size * 0.02
        );
        ctx.stroke();
        cx += w;
      } else {
        const st = part.i || part.italic ? "italic " : "";
        const wt = part.b ? "700" : part.weight || weight;
        const fam = part.mono ? FONT_MONO : family;
        const sz = part.size || size;
        const txt = part.t || part.b || part.i || "";
        ctx.font = `${st}${wt} ${sz}px ${fam}`;
        ctx.fillStyle = part.color || color;
        ctx.fillText(txt, cx, y);
        cx += ctx.measureText(txt).width;
      }
    }
    ctx.restore();
    return totalW;
  }

  function drawWrappedText(ctx, text, x, y, maxW, opts = {}) {
    const {
      size = 24,
      weight = "400",
      family = FONT_SANS,
      color = COLORS.inkSoft,
      lineHeight = 1.42,
      align = "left",
    } = opts;
    ctx.save();
    ctx.font = `${weight} ${size}px ${family}`;
    ctx.fillStyle = color;
    ctx.textAlign = align;
    ctx.textBaseline = "top";
    const words = text.split(/\s+/);
    let line = "";
    let cy = y;
    const step = size * lineHeight;
    for (let i = 0; i < words.length; i++) {
      const test = line ? `${line} ${words[i]}` : words[i];
      if (ctx.measureText(test).width > maxW && line) {
        ctx.fillText(line, x, cy);
        line = words[i];
        cy += step;
      } else {
        line = test;
      }
    }
    if (line) {
      ctx.fillText(line, x, cy);
      cy += step;
    }
    ctx.restore();
    return cy - y;
  }

  // ---------- Observatory Chrome (Header + Timeline) ----------
  function drawHeader(ctx, opts) {
    const { surveyTag, actIndex, actCount, actLabel, accent } = opts;
    ctx.save();
    // Subtle top divider line
    ctx.strokeStyle = "rgba(148, 163, 184, 0.14)";
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(80, 96);
    ctx.lineTo(W - 80, 96);
    ctx.stroke();

    const pw = drawPill(ctx, 80, 44, surveyTag, {
      bg: hexToRgba(accent, 0.14),
      border: hexToRgba(accent, 0.5),
      color: accent,
    });

    ctx.font = `600 17px ${FONT_MONO}`;
    ctx.fillStyle = COLORS.inkMuted;
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    const idxStr = String(actIndex + 1).padStart(2, "0");
    const cntStr = String(actCount).padStart(2, "0");
    ctx.fillText(`${idxStr} / ${cntStr}  ·  ${actLabel.toUpperCase()}`, 80 + pw + 22, 61);

    drawPill(ctx, W - 80, 44, "EXPLORATORY · UNREVIEWED ANALYSIS", {
      align: "right",
      bg: "rgba(148, 163, 184, 0.08)",
      border: "rgba(148, 163, 184, 0.28)",
      color: COLORS.inkMuted,
      font: `600 13.5px ${FONT_MONO}`,
      h: 32,
    });
    ctx.restore();
  }

  function drawTimeline(ctx, t, duration, chapters, accent) {
    ctx.save();
    const x0 = 80;
    const x1 = W - 210;
    const barW = x1 - x0;
    const barY = 1044;
    const barH = 5;

    // Segmented tracks
    const gap = 8;
    for (let i = 0; i < chapters.length; i++) {
      const ch = chapters[i];
      const sx = x0 + (ch.t0 / duration) * barW + (i > 0 ? gap / 2 : 0);
      const ex = x0 + (ch.t1 / duration) * barW - (i < chapters.length - 1 ? gap / 2 : 0);
      const sw = Math.max(4, ex - sx);
      const active = t >= ch.t0 && t < ch.t1;
      const done = t >= ch.t1;
      const frac = done ? 1 : active ? clamp01((t - ch.t0) / (ch.t1 - ch.t0)) : 0;

      roundRectPath(ctx, sx, barY, sw, barH, 3);
      ctx.fillStyle = "rgba(148, 163, 184, 0.22)";
      ctx.fill();

      if (frac > 0) {
        roundRectPath(ctx, sx, barY, Math.max(4, sw * frac), barH, 3);
        ctx.fillStyle = active ? accent : hexToRgba(accent, 0.55);
        ctx.fill();
      }

      // Chapter mini-label above bar
      ctx.font = `${active ? "700" : "500"} 13.5px ${FONT_SANS}`;
      ctx.fillStyle = active ? COLORS.ink : done ? COLORS.inkMuted : COLORS.inkDim;
      ctx.textAlign = "left";
      ctx.textBaseline = "bottom";
      ctx.fillText(ch.short, sx + 2, barY - 7);
    }

    // Timecode
    const fmt = (sec) => {
      const s = Math.max(0, Math.floor(sec));
      return `${Math.floor(s / 60)}:${String(s % 60).padStart(2, "0")}`;
    };
    ctx.font = `600 16px ${FONT_MONO}`;
    ctx.fillStyle = COLORS.inkMuted;
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    ctx.fillText(`${fmt(t)} / ${fmt(duration)}`, W - 80, barY + 1);
    ctx.restore();
  }

  function drawSceneHeading(ctx, title, subtitle, accent, alpha = 1, y = 122) {
    ctx.save();
    ctx.globalAlpha *= alpha;
    ctx.font = `700 44px ${FONT_SANS}`;
    ctx.fillStyle = COLORS.ink;
    ctx.textAlign = "left";
    ctx.textBaseline = "top";
    ctx.fillText(title, 80, y);

    if (subtitle) {
      ctx.font = `400 22px ${FONT_SANS}`;
      ctx.fillStyle = COLORS.inkSoft;
      ctx.fillText(subtitle, 80, y + 54);
    }
    ctx.restore();
  }

  // ---------- Celestial Primitives ----------
  function drawGlowStar(ctx, x, y, r, coreColor = "#FFFBEB", haloColor = "#38BDF8", spikeAlpha = 0.55) {
    ctx.save();
    ctx.globalCompositeOperation = "lighter";
    const g = ctx.createRadialGradient(x, y, r * 0.1, x, y, r * 4.5);
    g.addColorStop(0, coreColor);
    g.addColorStop(0.24, hexToRgba(haloColor, 0.85));
    g.addColorStop(0.55, hexToRgba(haloColor, 0.22));
    g.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(x, y, r * 4.5, 0, Math.PI * 2);
    ctx.fill();

    if (spikeAlpha > 0) {
      const spLen = r * 4.2;
      ctx.strokeStyle = hexToRgba(coreColor, spikeAlpha * 0.7);
      ctx.lineWidth = Math.max(1.2, r * 0.18);
      ctx.beginPath();
      ctx.moveTo(x - spLen, y);
      ctx.lineTo(x + spLen, y);
      ctx.moveTo(x, y - spLen);
      ctx.lineTo(x, y + spLen);
      ctx.stroke();
    }
    ctx.restore();

    ctx.save();
    ctx.fillStyle = coreColor;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  function drawPlanet(ctx, x, y, r, baseColor = "#F59E0B", darkColor = "#451A03", rimColor = "#FDE68A") {
    ctx.save();
    // Subtle outer glow
    const hg = ctx.createRadialGradient(x, y, r * 0.8, x, y, r * 2.2);
    hg.addColorStop(0, hexToRgba(baseColor, 0.35));
    hg.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = hg;
    ctx.beginPath();
    ctx.arc(x, y, r * 2.2, 0, Math.PI * 2);
    ctx.fill();

    // Lit sphere
    const sg = ctx.createRadialGradient(x - r * 0.35, y - r * 0.35, r * 0.1, x, y, r);
    sg.addColorStop(0, rimColor);
    sg.addColorStop(0.42, baseColor);
    sg.addColorStop(1, darkColor);
    ctx.fillStyle = sg;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  function drawBlackHole(ctx, x, y, r, glowHex = "#A78BFA", t = 0) {
    ctx.save();
    // Soft gravitational halo
    const g = ctx.createRadialGradient(x, y, r * 0.85, x, y, r * 3.8);
    g.addColorStop(0, hexToRgba(glowHex, 0.85));
    g.addColorStop(0.22, hexToRgba(glowHex, 0.34));
    g.addColorStop(0.55, hexToRgba(glowHex, 0.08));
    g.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(x, y, r * 3.8, 0, Math.PI * 2);
    ctx.fill();

    // Subtle shimmering lensing ring
    ctx.strokeStyle = hexToRgba("#E9D5FF", 0.82);
    ctx.lineWidth = Math.max(2, r * 0.13);
    ctx.beginPath();
    ctx.arc(x, y, r * 1.12, 0, Math.PI * 2);
    ctx.stroke();

    // Rotating subtle highlight arc
    ctx.strokeStyle = hexToRgba("#FFFFFF", 0.55);
    ctx.lineWidth = Math.max(1.5, r * 0.09);
    ctx.beginPath();
    ctx.arc(x, y, r * 1.15, t * 0.8, t * 0.8 + 1.1);
    ctx.stroke();

    // Event horizon shadow
    ctx.fillStyle = "#03050A";
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  function drawArrow(ctx, x1, y1, x2, y2, color = COLORS.cyan, lw = 3, head = 12) {
    const dx = x2 - x1;
    const dy = y2 - y1;
    const len = Math.hypot(dx, dy);
    if (len < 2) return;
    const ang = Math.atan2(dy, dx);
    ctx.save();
    ctx.strokeStyle = color;
    ctx.fillStyle = color;
    ctx.lineWidth = lw;
    ctx.lineCap = "round";
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2 - Math.cos(ang) * (head * 0.65), y2 - Math.sin(ang) * (head * 0.65));
    ctx.stroke();

    ctx.beginPath();
    ctx.moveTo(x2, y2);
    ctx.lineTo(x2 - head * Math.cos(ang - 0.42), y2 - head * Math.sin(ang - 0.42));
    ctx.lineTo(x2 - head * Math.cos(ang + 0.42), y2 - head * Math.sin(ang + 0.42));
    ctx.closePath();
    ctx.fill();
    ctx.restore();
  }

  function drawCurvedOrbitArrow(ctx, cx, cy, rx, ry, startAng, endAng, color, lw = 3, head = 12, rot = 0) {
    ctx.save();
    ctx.translate(cx, cy);
    ctx.rotate(rot);
    const steps = 48;
    ctx.strokeStyle = color;
    ctx.lineWidth = lw;
    ctx.lineCap = "round";
    ctx.beginPath();
    for (let i = 0; i <= steps; i++) {
      const a = lerp(startAng, endAng, i / steps);
      const px = rx * Math.cos(a);
      const py = ry * Math.sin(a);
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.stroke();

    // Arrowhead at endAng
    const a1 = endAng;
    const a0 = lerp(startAng, endAng, 0.96);
    const ex = rx * Math.cos(a1);
    const ey = ry * Math.sin(a1);
    const tx = ex - rx * Math.cos(a0);
    const ty = ey - ry * Math.sin(a0);
    const ang = Math.atan2(ty, tx);
    ctx.fillStyle = color;
    ctx.beginPath();
    ctx.moveTo(ex, ey);
    ctx.lineTo(ex - head * Math.cos(ang - 0.44), ey - head * Math.sin(ang - 0.44));
    ctx.lineTo(ex - head * Math.cos(ang + 0.44), ey - head * Math.sin(ang + 0.44));
    ctx.closePath();
    ctx.fill();
    ctx.restore();
  }

  // ---------- Stat KPI Card ----------
  function drawStatCard(ctx, x, y, w, h, opts) {
    const { value, label, sub = "", color = COLORS.cyan, p = 1 } = opts;
    const ep = easeOutCubic(p);
    ctx.save();
    ctx.globalAlpha *= ep;
    const dy = (1 - ep) * 18;
    drawGlassCard(ctx, x, y + dy, w, h, { accent: color, accentSide: "top", r: 16 });
    ctx.font = `800 46px ${FONT_SANS}`;
    ctx.fillStyle = color;
    ctx.textAlign = "left";
    ctx.textBaseline = "top";
    ctx.fillText(value, x + 26, y + dy + 22);

    ctx.font = `700 20px ${FONT_SANS}`;
    ctx.fillStyle = COLORS.ink;
    ctx.fillText(label, x + 26, y + dy + 82);

    if (sub) {
      ctx.font = `400 17px ${FONT_SANS}`;
      ctx.fillStyle = COLORS.inkMuted;
      ctx.fillText(sub, x + 26, y + dy + 112);
    }
    ctx.restore();
  }

  // ---------- Publication-Crisp Dark Chart Frame ----------
  function drawChartFrame(ctx, rect, opts = {}) {
    const {
      xTicks = [],
      yTicks = [],
      xMap,
      yMap,
      xLabelParts = null,
      yLabelParts = null,
      title = "",
      card = true,
      cardPad = { l: 82, r: 28, t: 54, b: 68 },
    } = opts;

    if (card) {
      drawGlassCard(
        ctx,
        rect.x - cardPad.l,
        rect.y - cardPad.t,
        rect.w + cardPad.l + cardPad.r,
        rect.h + cardPad.t + cardPad.b,
        { r: 16, fill: "rgba(10, 17, 32, 0.82)" }
      );
    }

    ctx.save();
    // Gridlines
    ctx.strokeStyle = COLORS.grid;
    ctx.lineWidth = 1;
    for (const tk of xTicks) {
      const px = xMap(tk.v);
      if (px < rect.x - 1 || px > rect.x + rect.w + 1) continue;
      ctx.beginPath();
      ctx.moveTo(px, rect.y);
      ctx.lineTo(px, rect.y + rect.h);
      ctx.stroke();
    }
    for (const tk of yTicks) {
      const py = yMap(tk.v);
      if (py < rect.y - 1 || py > rect.y + rect.h + 1) continue;
      ctx.beginPath();
      ctx.moveTo(rect.x, py);
      ctx.lineTo(rect.x + rect.w, py);
      ctx.stroke();
    }

    // Axes frame (left & bottom strong, top & right faint)
    ctx.strokeStyle = "rgba(148, 163, 184, 0.22)";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(rect.x, rect.y, rect.w, rect.h);

    ctx.strokeStyle = COLORS.axis;
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    ctx.moveTo(rect.x, rect.y);
    ctx.lineTo(rect.x, rect.y + rect.h);
    ctx.lineTo(rect.x + rect.w, rect.y + rect.h);
    ctx.stroke();

    // Ticks & tick labels
    ctx.font = `500 16px ${FONT_MONO}`;
    ctx.fillStyle = COLORS.inkMuted;
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (const tk of xTicks) {
      const px = xMap(tk.v);
      if (px < rect.x - 1 || px > rect.x + rect.w + 1) continue;
      ctx.strokeStyle = COLORS.axis;
      ctx.beginPath();
      ctx.moveTo(px, rect.y + rect.h);
      ctx.lineTo(px, rect.y + rect.h + 6);
      ctx.stroke();
      const lines = String(tk.label).split("\n");
      lines.forEach((ln, idx) => {
        ctx.fillText(ln, px, rect.y + rect.h + 10 + idx * 19);
      });
    }

    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (const tk of yTicks) {
      const py = yMap(tk.v);
      if (py < rect.y - 1 || py > rect.y + rect.h + 1) continue;
      ctx.strokeStyle = COLORS.axis;
      ctx.beginPath();
      ctx.moveTo(rect.x - 6, py);
      ctx.lineTo(rect.x, py);
      ctx.stroke();
      ctx.fillText(String(tk.label), rect.x - 11, py);
    }

    // Chart title
    if (title) {
      ctx.font = `700 21px ${FONT_SANS}`;
      ctx.fillStyle = COLORS.ink;
      ctx.textAlign = "left";
      ctx.textBaseline = "bottom";
      ctx.fillText(title, rect.x, rect.y - 14);
    }

    // Axis labels
    if (xLabelParts) {
      drawRichLine(ctx, xLabelParts, rect.x + rect.w / 2, rect.y + rect.h + cardPad.b - 14, {
        size: 19,
        weight: "600",
        color: COLORS.inkSoft,
        align: "center",
      });
    }
    if (yLabelParts) {
      ctx.save();
      ctx.translate(rect.x - cardPad.l + 24, rect.y + rect.h / 2);
      ctx.rotate(-Math.PI / 2);
      drawRichLine(ctx, yLabelParts, 0, 0, {
        size: 19,
        weight: "600",
        color: COLORS.inkSoft,
        align: "center",
      });
      ctx.restore();
    }
    ctx.restore();
  }

  // ---------- Poster Play Badge ----------
  function drawPosterBadge(ctx, durationStr, accent) {
    ctx.save();
    // Bottom-right refined play pill + centered glass play button
    const cx = W - 180;
    const cy = H - 155;
    const r = 46;
    const g = ctx.createRadialGradient(cx, cy, 4, cx, cy, r * 1.9);
    g.addColorStop(0, hexToRgba(accent, 0.42));
    g.addColorStop(1, "rgba(0,0,0,0)");
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(cx, cy, r * 1.9, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = "rgba(8, 13, 25, 0.84)";
    ctx.strokeStyle = accent;
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.arc(cx, cy, r, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();

    // Play triangle
    ctx.fillStyle = COLORS.ink;
    ctx.beginPath();
    ctx.moveTo(cx - 12, cy - 19);
    ctx.lineTo(cx + 22, cy);
    ctx.lineTo(cx - 12, cy + 19);
    ctx.closePath();
    ctx.fill();

    drawPill(ctx, cx, cy + 62, `WATCH EXPLAINER · ${durationStr} · 1080p`, {
      align: "center",
      bg: "rgba(8, 13, 25, 0.88)",
      border: hexToRgba(accent, 0.65),
      color: COLORS.ink,
      font: `700 14px ${FONT_MONO}`,
      h: 32,
      padX: 16,
    });
    ctx.restore();
  }

  global.EX = {
    W,
    H,
    FPS,
    FONT_SANS,
    FONT_MONO,
    COLORS,
    clamp,
    clamp01,
    lerp,
    invLerp,
    subP,
    smoothstep,
    easeOutCubic,
    easeInCubic,
    easeInOutCubic,
    easeOutQuart,
    easeOutBack,
    sceneAlpha,
    mulberry32,
    hexToRgba,
    drawSpaceBackdrop,
    roundRectPath,
    drawGlassCard,
    drawPill,
    drawRichLine,
    drawWrappedText,
    drawHeader,
    drawTimeline,
    drawSceneHeading,
    drawGlowStar,
    drawPlanet,
    drawBlackHole,
    drawArrow,
    drawCurvedOrbitArrow,
    drawStatCard,
    drawChartFrame,
    drawPosterBadge,
  };
})(window);
