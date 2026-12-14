args <- setdiff(commandArgs(trailingOnly = TRUE), "--args")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- if (length(script_arg)) sub("^--file=", "", script_arg[1]) else
    sys.frame(1)$ofile
package_dir <- normalizePath(file.path(dirname(script_file), "..", ".."))
input_file <- if (length(args) >= 1L) args[1] else
    file.path(package_dir, "..", "original_data.h5")
extdata_dir <- if (length(args) >= 2L) args[2] else
    file.path(package_dir, "inst", "extdata")

source <- hdf5r::H5File$new(input_file, mode = "r")
attr_names <- hdf5r::h5attr_names(source)
root_attrs <- setNames(lapply(attr_names, function(name) {
    hdf5r::h5attr(source, name)
}), attr_names)
shape <- source[["matrix/shape"]][]
values <- source[["matrix/data"]][]
indices <- source[["matrix/indices"]][] + 1L
indptr <- source[["matrix/indptr"]][]
feature_type <- source[["matrix/features/feature_type"]][]
source$close_all()

if (shape[1] < 30000L || shape[2] < 2500L) {
    stop("The source must contain at least 30,000 genes and 2,500 cells.")
}
counts <- Matrix::sparseMatrix(
    i = indices,
    j = rep.int(seq_len(shape[2]), diff(indptr)),
    x = values,
    dims = shape
)

make_barcodes <- function(n) {
    bases <- c("A", "C", "G", "T")
    barcodes <- character()
    while (length(barcodes) < n) {
        barcodes <- unique(c(barcodes, replicate(n - length(barcodes),
            paste0(sample(bases, 16L, replace = TRUE), collapse = ""))))
    }
    paste0(barcodes[seq_len(n)], "-1")
}

write_matrix <- function(path, rows, columns, separator, gzip_level) {
    x <- counts[rows, columns, drop = FALSE]
    output <- hdf5r::H5File$new(path, mode = "w")
    on.exit(output$close_all(), add = TRUE)
    for (name in names(root_attrs)) output$create_attr(name, robj = root_attrs[[name]])
    matrix_group <- output$create_group("matrix")
    features <- matrix_group$create_group("features")
    write_dataset <- function(group, name, value) {
        chunk_dims <- if (is.null(gzip_level)) NULL else
            min(length(value), 32768L)
        dtype <- if (is.character(value)) hdf5r::guess_dtype(value,
            scalar = FALSE, string_len = max(nchar(value, type = "bytes"))) else NULL
        dataset <- group$create_dataset(name, robj = value, dtype = dtype,
            chunk_dims = chunk_dims, gzip_level = gzip_level)
        dataset$create_attr("rhdf5-NA.OK", robj = 1L)
        dataset$close()
    }
    genes <- sprintf(paste0("SYNTHETIC", separator, "GENE", separator,
        "%05d"), seq_len(nrow(x)))
    write_dataset(matrix_group, "barcodes", make_barcodes(ncol(x)))
    write_dataset(matrix_group, "data", as.numeric(x@x))
    write_dataset(matrix_group, "indices", as.integer(x@i))
    write_dataset(matrix_group, "indptr", as.integer(x@p))
    write_dataset(matrix_group, "shape", as.integer(dim(x)))
    write_dataset(features, "_all_tag_keys", "genome")
    write_dataset(features, "feature_type", feature_type[rows])
    write_dataset(features, "genome", rep("unknown", nrow(x)))
    write_dataset(features, "id", genes)
    write_dataset(features, "name", genes)
}

set.seed(2026)
large_rows <- sample.int(shape[1], 30000L)
large_columns <- sample.int(shape[2], 2500L)
example_detection <- Matrix::rowSums(counts[large_rows, large_columns,
    drop = FALSE] > 0)
example_rows <- large_rows[order(example_detection, decreasing = TRUE)[
    seq_len(1000L)]]
example_cells <- large_columns[Matrix::colSums(counts[example_rows,
    large_columns, drop = FALSE] > 0) > 250L]
if (length(example_cells) < 100L) {
    stop("The source does not contain 100 cells with 251 detected selected genes.")
}
example_columns <- sample(example_cells, 100L)
dir.create(file.path(extdata_dir, "testdata"), recursive = TRUE,
    showWarnings = FALSE)
dir.create(file.path(extdata_dir, "exampledata"), recursive = TRUE,
    showWarnings = FALSE)
write_matrix(file.path(extdata_dir, "testdata", "data.h5"),
    large_rows, large_columns, "_", 9L)
write_matrix(file.path(extdata_dir, "exampledata", "data.h5"),
    example_rows, example_columns, "-", NULL)