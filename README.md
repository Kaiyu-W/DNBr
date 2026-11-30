# DNBr

This code is written in `R` to compute the **Dynamic Network Biomarkers** (**DNB**) model developed by ChenLab at CAS, China.

If you're interested in this subject, please:
- go to http://sysbio.sibcb.ac.cn/sysbio/cb/chenlab/LuonanChen.htm or  
- email lnchen@sjtu.edu.cn to let us know.  

To install this package, use the following command in R:
```r
devtools::install_github("Kaiyu-W/DNBr")
```

## Example
```r
library(DNBr)
data(data.example)
data(meta.example)

a <- DNBcompute(data.example, meta.example)
b <- DNBfilter(a, ntop = 5)
DNBplot(b, show = TRUE, save_pdf = FALSE)
```

## Notes
#### Reproducibility
Set `force_allgene = TRUE` in `DNBfilter()` to reproduce outputs from earlier versions.

#### Performance Tuning
To achieve the best performance with **DNBr**, especially when processing **large-scale datasets**, we recommend optimizing both the underlying linear algebra library and the parallel strategy according to your operating system. For small datasets, the default settings are usually sufficient.

##### 1. Leverage Multi-threaded BLAS (Crucial for Speed)
The core correlation computation in DNBr uses vectorized `crossprod`, which is heavily optimized by BLAS libraries.
*   **Check your setup**: Run `sessionInfo()` or `extSoftVersion()["BLAS"]` in R to see which BLAS library is linked.
*   **Linux/macOS**: Most distributions link R to **OpenBLAS** or use the **Accelerate** framework by default. You are likely already getting multi-threaded acceleration.
*   **Windows**: The default CRAN R installation often uses a single-threaded reference BLAS. For significant speedups, we strongly recommend linking R to **OpenBLAS** or **Intel MKL**. Alternatively, you can combine single-threaded BLAS with aggressive multi-process concurrency to achieve acceleration.

##### 2. Smart Parallel Strategy
The `precomputed_cor` argument and parallel backend behave differently across platforms to balance speed and memory stability:

*   **On Linux/macOS (`multicore`)**:
    *   The package defaults to using pre-computed matrices internally because `multicore` (forking) shares memory efficiently without serialization overhead. This provides the fastest possible execution for large datasets.
    *   **Note**: Setting `precomputed_cor = TRUE` has no additional effect here as it is already enabled by default. If you wish to disable this behavior (e.g., to save memory), you must set `avoid_multicore = TRUE`.

*   **On Windows (`multisession` or `avoid_multicore = TRUE`)**:
    *   **Serialization Overhead**: Unlike `multicore`, `multisession` transfers data between processes via serialization. This can lead to significant memory overhead and potential "connection errors" when handling large correlation matrices. **Use with caution on large datasets.**
    *   **Recommended Backend**: We recommend installing the optional **`future.mirai`** package (`install.packages("future.mirai")`). DNBr will automatically detect and use it, which **can significantly mitigate** serialization issues compared to the default `multisession`, though it does not guarantee a complete solution for extremely large objects.
    *   **Memory Control via `precomputed_cor`**: To avoid memory spikes caused by serializing large pre-computed matrices, you can control the behavior using the `precomputed_cor` parameter. This parameter is effective on Windows (or when `avoid_multicore = TRUE`) and also applies in `DNBfilter` when the cache is missed (see point 3).
    *   **Fallback Strategy**: If you still encounter stability issues or memory limits, we recommend switching to **serial mode** (`n_cores = 1`) while ensuring your R is linked to a **multi-threaded BLAS** (OpenBLAS/MKL). Although this disables group-level parallelism, the underlying BLAS threads will still accelerate the heavy correlation calculations, often yielding the best stability-to-performance ratio on Windows.

##### 3. Managing Correlation Cache in `DNBfilter`
*   **Automatic Hit**: `DNBfilter` checks if the input object's `@cor_mat` matches the required gene set. If it hits, it uses the cache directly, bypassing the `precomputed_cor` setting.
*   **Manual Control**: You can use `ComputeCorMat()` to pre-calculate and store the matrix, or `ClearCorMat()` to free up memory before running `DNBfilter`. This allows you to fine-tune memory usage during iterative filtering steps, especially when `force_allgene = TRUE` causes a cache miss.

---

For more details, please refer to the vignette by running `vignette("DNBr")` or check specific function documentation using `?DNBr::function` in R.
