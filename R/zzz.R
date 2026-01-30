#' @keywords internal
.onAttach <- function(libname, pkgname) {
    packageStartupMessage(
        "MetaDEG version ", utils::packageVersion("MetaDEG"), "\n",
        "For citation information, type: citation('MetaDEG')\n",
        "For help getting started, type: vignette('MetaDEG-intro')"
    )
}
