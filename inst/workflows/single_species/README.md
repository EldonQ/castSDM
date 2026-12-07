# Single-Species Environmental Scenario Workflow (`castSDM`)

Launch a general-purpose, manifest-driven workflow for any species, study domain, and aligned environmental raster library:

```r
castSDM::cast_workflow(
  path = project_dir,
  data_dir = env_dir,
  occurrence_file = occurrence_csv,
  species = taxon_id,
  settings = list(
    domain_mask = "study_mask.tif",
    layer_manifest = "layer_manifest.csv",
    input_type = "coordinates"
  ),
  design_only = TRUE
)
```

`coordinates` reads `lon` and `lat` (projected CRS matching `domain_mask`, or WGS84 with explicit `occurrence_crs`). `gbif` reads standard GBIF WGS84 occurrence fields. Run `00_RUN_ALL.R` or launch the interactive browser via `05_SHINY.R` / `castSDM::cast_app()`.
