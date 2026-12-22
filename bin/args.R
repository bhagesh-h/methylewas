# Command line helper shared by the scripts in bin/: --name value pairs, no positional arguments.
parse_args <- function(defaults, required = character()) {
    raw <- commandArgs(trailingOnly = TRUE)
    if (length(raw) %% 2 != 0) stop("Arguments must be --name value pairs")
    opt <- defaults
    if (length(raw)) {
        keys <- sub("^--", "", raw[c(TRUE, FALSE)])
        unknown <- setdiff(keys, names(defaults))
        if (length(unknown)) stop("Unknown argument: ", paste(unknown, collapse = ", "))
        opt[keys] <- raw[c(FALSE, TRUE)]
    }
    for (k in names(defaults)) {
        if (is.numeric(defaults[[k]])) opt[[k]] <- as.numeric(opt[[k]])
        if (is.logical(defaults[[k]])) opt[[k]] <- as.logical(opt[[k]])
    }
    empty <- required[vapply(required, function(k) !nzchar(opt[[k]]), logical(1))]
    if (length(empty)) stop("Missing argument: ", paste0("--", empty, collapse = ", "))
    opt
}

write_versions <- function(process, packages) {
    lines <- c(sprintf('"%s":', process), sprintf("    r-base: %s", getRversion()),
               vapply(packages, function(p) sprintf("    %s: %s", p, packageVersion(p)), character(1)))
    writeLines(lines, "versions.yml")
}

script_dir <- function() dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
