build_model_registry <- function() {
  data.table::data.table(
    model_id = paste0("M", 0:5),
    hierarchy = c(
      "SWE hierarchy", "SWE hierarchy", "SWE hierarchy", "SWE hierarchy",
      "Substitution sensitivity", "Substitution sensitivity"
    ),
    description = c(
      "April 1 SWE",
      "SWE + September PDSI",
      "M1 + April-June precipitation",
      "M2 + April-June Tmin/Tmax",
      "Oct-Mar precipitation + September SPI12 + April-June precipitation",
      "M4 + April-June Tmin/Tmax"
    ),
    predictor_string = c(
      "SWE_Ap1st",
      "SWE_Ap1st;PDSI_sept",
      "SWE_Ap1st;PDSI_sept;PCPN_spg",
      "SWE_Ap1st;PDSI_sept;PCPN_spg;Tmin_spg;Tmax_spg",
      "PCPN_fall_wint;SPI12_sept;PCPN_spg",
      "PCPN_fall_wint;SPI12_sept;PCPN_spg;Tmin_spg;Tmax_spg"
    )
  )[, n_predictors := lengths(strsplit(predictor_string, ";", fixed = TRUE))]
}

predictors_for_model <- function(registry, model_id) {
  requested_model_id <- as.character(model_id)[1]
  x <- registry[registry[["model_id"]] == requested_model_id]
  if (nrow(x) != 1L) {
    stop("Expected exactly one registry row for ", requested_model_id, ".")
  }
  strsplit(x$predictor_string, ";", fixed = TRUE)[[1]]
}

all_registered_predictors <- function(registry) {
  unique(unlist(strsplit(registry$predictor_string, ";", fixed = TRUE)))
}
