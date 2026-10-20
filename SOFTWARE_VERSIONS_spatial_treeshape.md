# Software — 05_spatial_variance, 06_tree_shape, figures

Dependencies for the spatial‑variance, tree‑shape and figure code (merge into the
repository‑level `SOFTWARE_VERSIONS.md`). Pin to the versions you ran.

## R (≥ 4.1)
| Package | Used for |
|---------|----------|
| `ape` | tree I/O, node depths, `keep.tip` / `drop.tip` |
| `dplyr`, `tidyr` | data wrangling |
| `ggplot2`, `patchwork` | figures |
| `svglite` | SVG panel export |

```r
install.packages(c("ape", "dplyr", "tidyr", "ggplot2", "patchwork", "svglite"))
```

## Python (≥ 3.9)
| Package | Used for |
|---------|----------|
| `numpy` | distance matrices, geometry |
| `Pillow` | image handling / panel assembly |
| `matplotlib` | histology + distance‑matrix rendering |
| `openslide-python` + OpenSlide C library | reading `.ndpi` whole‑slide images — **only** for the histology figure scripts (`figures/histology_stacks.py`, `figures/build_supp_figure.py`); the spatial / tree‑shape code does not need it |

```sh
pip install numpy pillow matplotlib
pip install openslide-python      # only for the histology figures
```
