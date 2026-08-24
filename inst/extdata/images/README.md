# OmniPhenoR deterministic image fixtures

These files are small, deterministic **scientific test fixtures** for the
OmniPhenoR image pipeline. They are synthetic and are not field evidence.

They are intended to complement `pheno_data()` and `pheno_validation_data()`
with physical files that exercise the real image-I/O layer.

## Images

| File | Purpose |
|---|---|
| `leaf_rgb.png` | RGB leaf with known leaf and lesion masks |
| `leaf_mask.png` | binary ground-truth leaf mask |
| `lesion_mask.png` | binary ground-truth lesion mask |
| `leaf_gray.png` | lossless grayscale derivative |
| `canopy_rgb.png` | 12 synthetic plants with known detection boxes |
| `multi_leaf_rgb.png` | five visible overlapping leaves |
| `multi_leaf_instances.tif` | 16-bit instance-label image, labels 0–5 |
| `leaf_with_scale.png` | exact 100-pixel scale bar representing 10 mm |
| `rgb_reference_chart.png` | six exact RGB reference patches |
| `tiny_leaf.tif` | small three-band TIFF for `terra` I/O |

## Ground truth

Ground-truth tables are stored in `inst/extdata/truth/`.

Important conventions:

- image dimensions use `width` = columns and `height` = rows;
- detection boxes use pixel-edge coordinates `xmin`, `ymin`, `xmax`, `ymax`;
- `xmax` and `ymax` are exclusive upper edges;
- YOLO coordinates are normalized to full image width/height;
- PNG masks encode background as 0 and foreground as 255;
- the instance TIFF uses integer labels 0, 1, 2, 3, 4, 5;
- the scale-bar endpoints are 100 pixels apart and represent exactly 10 mm;
- RGB reference values are recorded both as bytes and as 0–1 values.

## Reproducibility

`data-raw/image-fixtures/generate_omniphenor_image_fixtures.py` reproduces the
fixture family deterministically. It is a developer script only and does not
make Python a package dependency.

`data-raw/image-fixtures/verify_image_fixtures.R` verifies hashes and, when
optional packages are available, exercises `pheno_read()` through `magick` and
`terra`.

All assets are generated specifically for OmniPhenoR and are distributed under
the package license.
