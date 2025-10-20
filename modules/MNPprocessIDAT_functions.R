#' Modified version of the \link[minfi]{preprocessIllumnia}
#' normalization function
#'
#' \code{mnp_preprocess_illumina} works with single samples.
#' Normalize to 10,000 instead of
#' average normalization control intensity of first/reference sample
#'
#' @param rg_set object of class rg_set
#' @param bg.correct background correction
#' @param normalize either "controls" or "no"
#' @param ref reference intensity 10,000
#' @details See \link[minfi]{preprocessIllumnia} for more details.
#' @export
#' @import minfi

mnp_preprocess_illumina <- function(rg_set, bg.correct = TRUE, normalize = c("controls", "no"), ref=10000) {
  minfi:::.isRGOrStop(rg_set)
  normalize <- match.arg(normalize)

  if (normalize == "controls") {
    rg_set <- mnp_normalize_controls(rg_set, ref)
  }

  if (bg.correct) {
    rg_set <- minfi::bgcorrect.illumina(rg_set)
  }

  out <- preprocessRaw(rg_set)
  preprocess <- sprintf("Illumina_mnp, bg.correct = %s, normalize = %s, refIntensity = %d",
                        bg.correct, normalize, ref)

  ## TODO:
  ## The manifest package version is currently not updated
  ## since 'packageVersion(getManifest(rg_set))' fails.
  ## packageVersion expects a string
  out@preprocessMethod <- c(rg.norm = preprocess,
                            minfi = as.character(packageVersion("minfi")),
                            manifest = as.character(packageVersion(minfi:::.getManifestString(rg_set@annotation))))
  #packageVersion(getManifest(rg_set)))
  out
}

#' @describeIn mnp_preprocess_illumina
#' Modified version of \code{normalize.illumina.control}
#' called by\code{\link{mnp_preprocess_illumina}}
#'
#' \code{mnp_normalize_controls} works with single samples.
#' Normalize to 10,000 instead
#' of average normalization control intensity of first/reference sample
#' Called by \code{\link{mnp_preprocess_illumina}}
#'
#' @param rg_set an object of class rg_set
#' @param ref reference intensity 10,000
#' @export
#' @import minfi

mnp_normalize_controls <- function(rg_set, ref = 10000) {
  ## This function returns an rg_set, not a methylset
  ## code duplication
  green <- getGreen(rg_set)
  red <- getRed(rg_set)

  if (minfi:::.is450k(rg_set)
      || minfi:::.isEPIC(rg_set)
      || rg_set@annotation[1] == "IlluminaHumanMethylationEPICv2") {
    at_controls <- getControlAddress(rg_set,
                                     controlType = c("NORM_A", "NORM_T"))
    cg_controls <- getControlAddress(rg_set,
                                     controlType = c("NORM_C", "NORM_G"))
  } else if (minfi:::.is27k(rg_set)) {
    at_controls <- getControlAddress(rg_set,
                                     controlType = "Normalization-red")
    cg_controls <- getControlAddress(rg_set,
                                     controlType = "Normalization-green")
  } else {
    mnp_preprocess_illumina(rg_set,
                            bg.correct = TRUE,
                            normalize = "no",
                            ref = 10000)
  }
  green_avg <- colMeans(green[cg_controls, , drop = FALSE])
  red_avg <- colMeans(red[at_controls, , drop = FALSE])
  green_factor <- ref / green_avg
  red_factor <- ref / red_avg
  green <- sweep(green, 2, FUN = "*", green_factor)
  red <- sweep(red, 2, FUN = "*", red_factor)
  assay(rg_set, "green") <- green
  assay(rg_set, "red") <- red
  rg_set
}