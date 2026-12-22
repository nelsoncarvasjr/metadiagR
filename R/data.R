#' Doppler ultrasound for giant cell arteritis
#'
#' Accuracy of the halo sign in the temporal arteries (22 studies).
#'
#' @format A data frame with 22 rows:
#' \describe{
#'   \item{Study, Year}{first author with year, and year of publication}
#'   \item{TP, FP, FN, TN}{2x2 table}
#'   \item{Probe}{probe frequency in MHz; missing for one study, reported only as
#'     "> 10"}
#' }
#' @source Nakajima E, Moon FH, Carvas Junior N, et al. (2023). Accuracy of Doppler
#'   ultrasound in the diagnosis of giant cell arteritis: a systematic review and
#'   meta-analysis. \emph{Advances in Rheumatology}, 63, 5.
#'   \doi{10.1186/s42358-023-00286-3}. Fig. 4A and Table 1. Licensed under
#'   \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}; transcribed
#'   to a data frame.
"gca_halo"

#' QUADAS-2 judgements of the studies of giant cell arteritis
#'
#' Risk of bias and applicability concerns of the 22 studies in [gca_halo].
#'
#' @format A data frame with 22 rows: `Study` and seven columns with `"Low"`, `"High"` or
#'   `"Unclear"`: risk of bias (`bias_patients`, `bias_index`, `bias_reference`,
#'   `bias_flow`) and applicability (`appl_patients`, `appl_index`, `appl_reference`).
#' @source Nakajima E, Moon FH, Carvas Junior N, et al. (2023). \emph{Advances in
#'   Rheumatology}, 63, 5. \doi{10.1186/s42358-023-00286-3}. Fig. 2. Licensed under
#'   \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}; transcribed to a
#'   data frame.
"gca_quadas"

#' Duplex ultrasound for carotid stenosis of 70% to 99%
#'
#' Reference standard: digital subtraction angiography (9 studies).
#'
#' @format A data frame with 9 rows: `Study`, `Year` and the 2x2 table in `TP`,
#'   `FP`, `FN` and `TN` (carotid arteries).
#' @source Cassola N, Baptista-Silva JCC, Nakano LCU, et al. (2022). Duplex
#'   ultrasound for diagnosing symptomatic carotid stenosis in the extracranial
#'   segments. \emph{Cochrane Database of Systematic Reviews}, Issue 7, CD013172.
#'   \doi{10.1002/14651858.CD013172.pub2}. Fig. 9.
"carotid"

#' Transvaginal sonography and magnetic resonance imaging for endometriosis
#'
#' Two tests for rectosigmoid endometriosis, evaluated in the same 11 studies.
#'
#' @format A data frame with 22 rows, one per study and test:
#' \describe{
#'   \item{Study, Year}{first author with year, and year of publication}
#'   \item{Test}{`"TVS"` or `"MRI"`}
#'   \item{TP, FP, FN, TN}{2x2 table}
#'   \item{Age}{mean or median age of the patients}
#'   \item{Technique}{enhancement: `"bowel"` (bowel preparation or contrast),
#'     `"vaginal"` (vaginal gel or contrast) or `"none"`}
#' }
#' @source Pereira AMG, Brizon VSC, Carvas Junior N, et al. (2019). Can enhanced
#'   techniques improve the diagnostic accuracy of transvaginal sonography and
#'   magnetic resonance imaging for rectosigmoid endometriosis? A systematic review
#'   and meta-analysis. \emph{Journal of Obstetrics and Gynaecology Canada}.
#'   \doi{10.1016/j.jogc.2019.07.016}
"endometriosis"
