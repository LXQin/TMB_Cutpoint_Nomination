# Figure export settings (JNCI)

The figure scripts in `scripts/` write final paper figures to `outputs/final-paper-figures/` using `jnci_folder` and `jnci_dpi`.

Per JNCI (Oxford University Press) author guidelines for figures:

- Format: TIFF, LZW (lossless) compression
- Resolution: 900 dpi (top of OUP's 600-900 dpi range for combination art: color/halftone plus line/text). These figures mix color fills, facet lines, and text, so the combination-art range applies.
- Color mode: RGB

## Image dimensions

Width and height are kept the same as each figure's existing PNG export rather than forced to JNCI column width. These plots use fixed point-based font sizes (`theme_bw(base_size = ...)`) tuned for those dimensions; shrinking the canvas to column width without also shrinking the fonts makes text look oversized and can clip the legend. Typesetting will scale the high-resolution TIFF down to final column width.