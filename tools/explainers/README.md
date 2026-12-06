# Explainer Video Renderer

Reproducible, offline pipeline that renders silent 1080p (30 fps, H.264 `yuv420p`) motion-graphics explainer videos and static README poster thumbnails directly from each project's CSV catalogs, JSON summaries, spectra, and epoch data.

## Requirements

- Python 3.10+ with `numpy`, `pandas`, `scipy`, and `playwright`
- Local Chrome, Edge, or Playwright Chromium (`playwright install chromium`)
- `ffmpeg` on `PATH`

## Usage

Render all ten explainer videos and poster thumbnails:

```bash
python tools/explainers/render_explainers.py --all
```

Render a single project (`gravity`, `desi_fluxcalib`, `red_giant_lsp`, `red_giant_tidal_wall`, `slivan_resonance`, `triple_zlk`, `spin_orbit`, `chirality`, `euclid_agn`, or `dark_companions`):

```bash
python tools/explainers/render_explainers.py --project gravity
```

Fast keyframe & poster preview without encoding the full video:

```bash
python tools/explainers/render_explainers.py --project gravity --keyframes-only --keyframe-dir ./preview_frames
```

## Outputs

Each project writes to `<project>/video/`:
- `explainer.mp4` — 76 s, 1920 × 1080, 30 fps, H.264 (`+faststart`, stripped metadata)
- `poster.png` — 1920 × 1080 clickable README preview frame
