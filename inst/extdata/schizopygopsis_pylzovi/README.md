# Bundled real-data example: Schizopygopsis pylzovi

This fixture contains the verified single-species modeling dataset for
*Schizopygopsis pylzovi* (Qilian naked carp, Cyprinidae) used in the
`castSDM` software manuscript:

- `594` rows (`119` deduplicated 1 km occurrence cells + `475` background cells).
- Four selected predictors: bio04, topo_chinadem_elev, bio02, bio15 (`bio04`, `bio02`, `bio15` vary under 2085 SSP5-8.5; `topo_chinadem_elev` stays fixed).
- Spatial train/holdout split and 5 Voronoi spatial training folds (`1:5`).
- Aligned 20 x 25 (500-cell, 10 km Albers) regional `current.tif` and `future.tif` rasters centered on the species core distribution.

## Sources

- Du, T. et al. SchiSOFT: occurrence records of Schizothoracinae fishes (CC BY 4.0).
- Karger, D. N. et al. (2017/2021). CHELSA v2.1 present and 2071-2100 SSP5-8.5 ensemble mean (CC0 1.0).
- ChinaDEM 1 km elevation mosaic (static topography).

`sources.csv` records the MD5 checksums of the source inputs.
