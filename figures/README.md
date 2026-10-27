# Figures

Code to generate the manuscript figures, organised by figure. Final figures were assembled in Adobe Illustrator.

| Figure | Panel | Code |
|---|---|---|
| 1 | a (illustrations) | Made manually (BioRender, Adobe Illustrator, PowerPoint) |
| 1 | a (burdens, VAF), b | [`fig1/fig1.Rmd`](fig1/fig1.Rmd) |
| 2 | a | [`fig2_fig3/fig2a_index_tree.Rmd`](fig2_fig3/fig2a_index_tree.Rmd) |
| 2 | b | [`fig2_fig3/histology_stacks.py`](fig2_fig3/histology_stacks.py) (requires `.ndpi` whole-slide images, managed access) |
| 2 | c, d | [`fig2_fig3/export_panels.R`](fig2_fig3/export_panels.R) |
| 3 | a–d | [`fig2_fig3/export_panels.R`](fig2_fig3/export_panels.R) |
| 4 | a–e | [`fig4/fig4.Rmd`](fig4/fig4.Rmd) |
| Supplementary | | [`supplementary/supplementary_figures.Rmd`](supplementary/supplementary_figures.Rmd) |

See [`fig2_fig3/README.md`](fig2_fig3/README.md) for how to run the Figure 2 and 3 code and which output file corresponds to each panel.
