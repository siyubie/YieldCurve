Standardized R initialization package

Files in this folder:
  init_package.json

Expected R config:
  init_source = csv_dir
  init_dir = C:\Users\bie96\Dropbox\Yield\CodeAndData97\InitialValues\exports\Forward_MacroYields_199406_202512

The JSON package stores all initialization objects and metadata.
Matrix/vector payloads are exported in row-major order so that R
can rebuild them with matrix(..., byrow = TRUE).

Additional payload:
  s_hat2: AR(1) residual variances for state factors.
          First 3 use smoothed latent yield factors; remaining entries use macro series.
