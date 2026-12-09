# Figure 1

`outputs/Figure_1_final.pdf` (`.png`) is the Figure 1 page of the paper:
- **a** model overview and objective: vector crop of the approved artwork `data/approved_artwork/Fig_01.pdf`;
- **b–d** the version 1 (benchmark) knowledge graph, `02_knowledge_graphs/built_graphs/version_1/unified_graph.graphml`
  (22,951 nodes, 216,079 edges), the graph used for the external benchmarks.

| Panel | Shows |
|---|---|
| b | Layout of all 22,951 nodes (igraph DrL, seed 0) coloured by node type, over a fixed-seed sample of 40,000 edges |
| c | 22,951 nodes and 216,079 edges |
| d | 14,525 genes, 6,036 GO terms, 1,157 CellChat entities, 787 reactions, 218 metabolic tasks, 95 cell types, 83 cell states, 50 Hallmark gene sets |

The graph used for the in-house TNBC analyses (version 2, 39,247 nodes and 336,225 edges, adding Human-GEM metabolites
and pathways) is described in SI Appendix Table S1.

## Rebuild
1. `python extract_scripts/extract_fig1_graph_v1.py` (env `bgnmf`, through `limited.sh`): checks the graph against
   `02_knowledge_graphs/built_graphs/manifest.json` (sha256, node and edge counts, node kinds) and writes `data/`
   (`fig1_v1_graph_summary.csv`, `fig1_v1_layout.csv.gz`, `fig1_v1_edges_sample.csv.gz`, `input_manifest.json`).
2. `python extract_scripts/draw_fig1_bcd_v1.py` (env `bgnmf`): writes `outputs/panels/Figure_1_b_d.pdf/.png` and
   `Figure_1_{b,c,d}.pdf`.
3. `python extract_scripts/build_figure1_page.py` (env `fig4_pymupdf`): writes `outputs/Figure_1_final.pdf/.png` and
   `outputs/Figure_1_final_build.json`.

`Figure_1_complete.ipynb` (kernel `bgnmf`) reads `data/`, repeats the checks, draws b–d live and shows the compiled page.
