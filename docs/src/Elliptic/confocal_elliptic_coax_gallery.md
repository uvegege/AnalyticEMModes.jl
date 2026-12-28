# Confocal Elliptic Coax Gallery

This page collects pre-generated galleries for confocal elliptic coaxial waveguides. The images are embedded as static assets, so documentation builds do not rerun the gallery scripts.

Each case compares the analytical scalar modal fields against a finite-element reference on the same confocal annular geometry.

Some even/odd pairs in the narrow gap are almost degenerate: the TMe01 and TMo11 cutoffs are 13.18436 and 13.18438. The eigensolver returns arbitrary combinations of such pairs, so the numerical field is projected onto the span of the pair before plotting. The value `c` is the correlation with the analytical field.

## Moderate Gap

| Analytic scalar modes | Gridap scalar modes |
|:--:|:--:|
| ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_moderate_first_20_analytic_scalar_modes.png) | ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_moderate_first_20_gridap_scalar_modes.png) |

## Narrow Gap

| Analytic scalar modes | Gridap scalar modes |
|:--:|:--:|
| ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_narrow_gap_first_20_analytic_scalar_modes.png) | ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_narrow_gap_first_20_gridap_scalar_modes.png) |

## Eccentric Gap

| Analytic scalar modes | Gridap scalar modes |
|:--:|:--:|
| ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_eccentric_first_20_analytic_scalar_modes.png) | ![](../Assets/images/confocal_elliptic_coax_gallery/confocal_eccentric_first_20_gridap_scalar_modes.png) |
