Standardized R initialization package

Files in this folder:
  init_package.json

Expected R config:
  init_source = json_dir
  init_dir = code/Matlab_InitialValues/exports/Real_MacroYields_197108_202512

Source data:
  Real_MacroYields_197108_202512.csv

The JSON package stores all initialization objects and metadata.
Matrix/vector payloads are exported in row-major order so that R
can rebuild them with matrix(..., byrow = TRUE).

Additional payload:
  s_hat2: AR(1) residual variances for state factors.
          First 3 use smoothed latent yield factors; remaining entries use macro series.
