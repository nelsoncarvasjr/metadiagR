# Creates the data sets of the package from published reviews.
rd <- function(txt) read.csv(text = txt, stringsAsFactors = FALSE,
                             strip.white = TRUE, quote = "")

# Nakajima et al. (2023), Fig. 4A; probe frequency from Table 1 (CC BY 4.0)
gca_halo <- rd("Study,Year,TP,FP,FN,TN,Probe
Alarcon,2019,18,2,4,28,15
Aranda-Valera,2017,235,8,21,187,12
Aschwanden,2013,34,0,9,37,17
Bley,2008,24,2,12,21,10
Conway,2019,65,11,58,28,12
Croft,2015,29,1,7,50,13
Diamantopoulos,2014,44,4,2,38,13
Habib,2012,13,2,3,14,10
He,2022,11,2,9,41,18
Henry,2022,73,3,14,108,22
Hop,2020,14,5,11,56,16
Karahaliou,2006,18,3,4,30,11
Luqmani,2016,139,23,118,101,NA
Nesher,2002,12,12,2,43,15
Noumegni,2022,16,12,4,48,22
Prearo,2022,64,5,28,131,18
Reinhard,2004,28,0,15,40,10
Roncato,2017,24,0,6,12,18
Salvarani,2003,7,14,13,52,10
Schmidt,1997,28,2,6,76,10
Skoog,2022,71,1,12,117,18
Zarka,2022,56,2,4,136,18")

# Cassola et al. (2022), Fig. 9
carotid <- rd("Study,Year,TP,FP,FN,TN
Borisch,2003,30,7,3,33
D'Onofrio,2006,7,2,3,30
Eliasziw,1995,329,174,155,353
Faught,1994,100,29,33,608
Golledge,1999,28,9,5,49
Heijenbrok-Kal,2006,136,56,8,113
Link,1997,13,1,2,32
Nederkoorn,2002,126,41,18,128
Wolfle,2002,33,3,1,10")

# Pereira et al. (2019): counts provided by the author; Figs. 4 and 6, Table 1
endometriosis <- rd("Study,Year,Test,TP,FP,FN,TN,Age,Technique
Abrao,2007,TVS,53,0,1,50,33.8,bowel
Alborzi,2018,TVS,46,3,6,262,31,bowel
Andrade,2014,TVS,13,16,22,73,34,vaginal
Bazot,2009,TVS,59,0,4,29,31.8,none
Carbognin,2006,TVS,12,2,4,1,33,bowel
Cazalis,2012,TVS,14,2,5,4,35.4,none
Guerriero,2018,TVS,56,12,10,81,33,vaginal
Maggiore,2017,TVS,140,4,11,131,31.9,bowel
Mangler,2013,TVS,10,6,38,25,34,none
Saccardi,2012,TVS,4,3,2,45,32.3,vaginal
Vimercati,2012,TVS,14,4,4,68,34.3,none
Abrao,2007,MRI,45,1,9,49,33.8,vaginal
Alborzi,2018,MRI,40,9,12,256,31,vaginal
Andrade,2014,MRI,17,24,20,59,34,bowel
Bazot,2009,MRI,55,2,8,27,31.8,bowel
Carbognin,2006,MRI,8,1,8,2,33,bowel
Cazalis,2012,MRI,17,3,2,3,35.4,bowel
Guerriero,2018,MRI,61,5,5,88,33,bowel
Maggiore,2017,MRI,144,3,7,132,31.9,bowel
Mangler,2013,MRI,7,1,10,5,34,none
Saccardi,2012,MRI,4,2,2,46,32.3,vaginal
Vimercati,2012,MRI,18,0,0,72,34.3,bowel")

gca_halo$Study      <- paste(gca_halo$Study, gca_halo$Year)
carotid$Study       <- paste(carotid$Study, carotid$Year)
endometriosis$Study <- paste(endometriosis$Study, endometriosis$Year)

# Nakajima et al. (2023), Fig. 2 (CC BY 4.0). L = low, H = high, U = unclear.
# Columns: risk of bias (4 domains) and applicability (3 domains)
q <- c("LLHU LLL", "LLHU LLL", "LLHL LLL", "ULUL LLL", "HLHH HLL", "ULUL LLL",
       "LLLL LLL", "LLLL LUL", "UHHL LHL", "LLUL LLL", "ULLL LLL", "LLUL LLL",
       "LLHL LHL", "LLLL LLL", "LLUL LLL", "LLUL LLL", "ULUH LLL", "ULUL LLL",
       "HUHL HUH", "HLUL HLL", "LLUL LLL", "LLUL LLL")
q <- do.call(rbind, strsplit(sub(" ", "", q), ""))
q[] <- c(L = "Low", H = "High", U = "Unclear")[q]
colnames(q) <- c("bias_patients", "bias_index", "bias_reference", "bias_flow",
                 "appl_patients", "appl_index", "appl_reference")
gca_quadas <- data.frame(Study = gca_halo$Study, q, stringsAsFactors = FALSE)
# Counts printed in the figure (low, high, unclear)
stopifnot(identical(
  unname(vapply(gca_quadas[-1], function(v) paste(sum(v == "Low"), sum(v == "High"),
                                                  sum(v == "Unclear")), "")),
  c("13 3 6", "20 1 1", "4 7 11", "18 2 2", "19 3 0", "18 2 2", "21 1 0")))

for (d in c("gca_halo", "gca_quadas", "carotid", "endometriosis"))
  save(list = d, file = file.path("data", paste0(d, ".rda")), version = 2)
