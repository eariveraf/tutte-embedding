This simulation implements the random planar map model from Nina Holden’s [*The Tutte embedding of tree-weighted planar maps converges to Liouville quantum gravity*](https://arxiv.org/abs/2610.10501).

## Simulation

[`boltzmannBoundary.jl`](boltzmannBoundary.jl) samples the map and computes its Tutte embedding. Run it with `julia boltzmannBoundary.jl` to generate `tutte.html` and `tutte-viewer.js` in the repository root.

## AI-written viewer

GPT-6.3 Astra wrote the two files in [`viewer-by-gpt-6.3-astra/`](viewer-by-gpt-6.3-astra/).

- [`export_map.jl`](viewer-by-gpt-6.3-astra/export_map.jl) samples the random walk on the map and exports the simulation data.
- [`tutte-template.html`](viewer-by-gpt-6.3-astra/tutte-template.html) displays the embedding, random walk, and encoding walk.
