library(lubridate)
library(dplyr)
library(tidyr)
library(diptest)
library(purrr)

file_path="C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\data\\raw"
arth_name=file.path(file_path, "Arthropod emergence_10.17897_V285-Z265_data.txt")

arth_raw_dat=read.csv(arth_name, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
  na.strings = c("NA", "", "-9999", "-999"))

names(arth_raw_dat)[1:2]=c("Date", "Time")
arth_raw_dat$Date=as.Date(arth_raw_dat$Date, "%Y-%m-%d")

arth_raw_dat=arth_raw_dat%>%
  mutate(Year = year(Date), Month = month(Date), Day = day(Date),
         DOY = yday(Date))

PitCatches <- paste0("Plot_", LETTERS[1:8])
Pitfalls <- paste0("Days.", LETTERS[1:8])

# Rename exactly by trap letter, not by column position.
names(arth_raw_dat)[match(LETTERS[1:8], names(arth_raw_dat))] <- PitCatches
stopifnot(all(c(PitCatches, Pitfalls) %in% names(arth_raw_dat)))

# Keep trap days numeric, including any fractional days.
# Explicitly normalize missing codes in case they survived import.
arth_raw_dat <- arth_raw_dat %>%
  mutate(across(all_of(c(PitCatches, Pitfalls)), ~ { x <- as.numeric(as.character(.x))
    x[x %in% c(-9999, -999)]=NA
    x}))

# Gracilariidae to Gracillariidae
# Arigades franklinii to Agriades glandon

arth_raw_dat=arth_raw_dat%>%
  mutate(Family=if_else(Family=="Gracilariidae", "Gracillariidae", Family),
         Species= if_else(Species=="Arigades franklinii", "Arigades glandon", Species))

#creating a sampling unit ID
arth_raw_dat$UnitID=paste0(arth_raw_dat$Plot.ID,"_",arth_raw_dat$Year, "_", arth_raw_dat$DOY)

#Making a new variable to sort taxa of various level as they were in
#Schmidt et al. 2016 ecography paper. This will combine some families, which
#were not separated during the first few years of monitoring into one throughout the time series

arth_raw_dat$HoyeTaxon <- "Other"
arth_raw_dat[which(arth_raw_dat$Family=="Chironomidae"),"HoyeTaxon"] <- "Chironomidae"
arth_raw_dat[which(arth_raw_dat$Family=="Ceratopogonidae"),"HoyeTaxon"] <- "Chironomidae"
arth_raw_dat[which(arth_raw_dat$Family=="Coccoidea"),"HoyeTaxon"] <- "Coccoidea"
arth_raw_dat[which(arth_raw_dat$Order=="Collembola"),"HoyeTaxon"] <- "Collembola"
arth_raw_dat[which(arth_raw_dat$Order=="Acari"),"HoyeTaxon"] <- "Acari"
arth_raw_dat[which(arth_raw_dat$Family=="Culicidae"),"HoyeTaxon"] <- "Culicidae"
arth_raw_dat[which(arth_raw_dat$Family=="Ichneumonidae"),"HoyeTaxon"] <- "Ichneumonidae"
arth_raw_dat[which(arth_raw_dat$Family=="Linyphiidae"),"HoyeTaxon"] <- "Linyphiidae"
arth_raw_dat[which(arth_raw_dat$Family=="Lycosidae"),"HoyeTaxon"] <- "Lycosidae"
arth_raw_dat[which(arth_raw_dat$Family=="Muscidae"),"HoyeTaxon"] <- "Muscidae"
arth_raw_dat[which(arth_raw_dat$Family=="Anthomyiidae"),"HoyeTaxon"] <- "Muscidae"
arth_raw_dat[which(arth_raw_dat$Family=="Anthomyzidae"),"HoyeTaxon"] <- "Muscidae"
arth_raw_dat[which(arth_raw_dat$Family=="Nymphalidae"),"HoyeTaxon"] <- "Nymphalidae"
arth_raw_dat[which(arth_raw_dat$Family=="Phoridae"),"HoyeTaxon"] <- "Phoridae"
arth_raw_dat[which(arth_raw_dat$Family=="Sciaridae"),"HoyeTaxon"] <- "Sciaridae"
arth_raw_dat[which(arth_raw_dat$Family=="Mycetophilidae"),"HoyeTaxon"] <- "Sciaridae"

#+bumblebees for controlling mites
arth_raw_dat[which(arth_raw_dat$Genus=="Bombus"),"HoyeTaxon"] <- "Bombus"

# mark lycosid egg sacks for removal
arth_raw_dat[which(arth_raw_dat$Species=="Lycosidae egg sac"),"HoyeTaxon"] <- "Other"

arth_raw_data=arth_raw_dat%>%
  filter(Month %in% 6:8, HoyeTaxon != "Other") %>%
  mutate(CatchID = paste(Plot.ID, Year, DOY, HoyeTaxon, sep = "_"))

# A trap record is valid only when catch is observed and days > 0.
# When either is invalid, BOTH are NA in the analysis copy (arth_df).
valid_trap=function(count, days) {!is.na(count) & !is.na(days) & days > 0}

for (j in seq_along(PitCatches)) {
  catch_col <- PitCatches[j]
  days_col <- Pitfalls[j]

  valid <- valid_trap(arth_raw_data[[catch_col]],
                      arth_raw_data[[days_col]])

  arth_raw_data[[catch_col]][!valid]=NA
  arth_raw_data[[days_col]][!valid]=NA
}

# A genuine zero catch remains zero only if trap days are positive.
# do not assign zero to an unobserved catch or an invalid trap.

# 2. Aggregate catches within trap, taxon and sampling period

#return NA for all-missing groups.
sum_or_na=function(x) {if (all(is.na(x))) NA else sum(x, na.rm = TRUE)}

# retain the original maximum rather than summing duplicate sampling effort,
# from trap days eing repeated across taxon
# Because invalid pairs were masked first, an invalid catch never
# contributes to this maximum.
max_or_na=function(x) {if (all(is.na(x))) NA else max(x, na.rm = TRUE)}

arth_raw_data=arth_raw_data%>%
  group_by(Plot.ID, Year, DOY, HoyeTaxon, CatchID)%>%
  summarise(across(all_of(PitCatches), sum_or_na),
            across(all_of(Pitfalls), max_or_na),.groups = "drop")%>%
  mutate(UnitID = paste(Plot.ID, Year, DOY, sep = "_"))

# Missing records do not contribute to totals, aggregate only those valid records. An entirely
# missing trap retains NA for catch AND effort.

calculate_totals=function(dat) {
    for (j in seq_along(PitCatches)) {
    valid <- valid_trap(dat[[PitCatches[j]]], dat[[Pitfalls[j]]])
    dat[[PitCatches[j]]][!valid]=NA
    dat[[Pitfalls[j]]][!valid]=NA}

  catch_mat=as.matrix(dat[, PitCatches, drop = FALSE])
  days_mat=as.matrix(dat[, Pitfalls, drop = FALSE])
  n_valid=rowSums(!is.na(catch_mat) & !is.na(days_mat))

  dat$TotalCatch1=rowSums(catch_mat, na.rm = TRUE)
  dat$TrapDays=rowSums(days_mat, na.rm = TRUE)

  dat$TotalCatch1[n_valid == 0]=NA
  dat$TrapDays[n_valid == 0]=NA

  dat$CatchPerTrapDay=dat$TotalCatch1/dat$TrapDays #not really used here

  dat
}

arth_raw_data=calculate_totals(arth_raw_data)

#### lycosids ####
##Correcting for clusters of juveline lycosids.
#We disregard any counts of lycosids over 3x standard deviation in trap catches

Lycosids=arth_raw_data%>%filter(HoyeTaxon == "Lycosidae")

Lh=Lycosids%>%filter(Year > 1996, Year < 2006, Plot.ID != "Art1")

Lhm=as.numeric(as.matrix(Lh[, PitCatches, drop = FALSE]))
Lhm=Lhm[!is.na(Lhm)]

TH=if(length(Lhm) >= 2L) {
  mean(Lhm) + 3 * sd(Lhm)
} else {NA}

Lycosids2=Lycosids

if (is.finite(TH)) {
  for (j in seq_along(PitCatches)) {
exclude=which(Lycosids2$Year>1996& #low catches
              !is.na(Lycosids2[[PitCatches[j]]])& #empty or NA catches
                Lycosids2[[PitCatches[j]]] > TH) #discard if over 3x SD
#do not create a zero catch.
    Lycosids2[[PitCatches[j]]][exclude]=NA
    Lycosids2[[Pitfalls[j]]][exclude]=NA}} else if (nrow(Lycosids2) > 0L) {
  warning("Lycosid threshold unavailable: too few valid reference catches.")
}

Lycosids2=calculate_totals(Lycosids2)

####MITES####
Mites2=arth_raw_data %>% filter(HoyeTaxon == "Acari")
Bombi=arth_raw_data%>%filter(HoyeTaxon == "Bombus")

# Match mite catches to bumblebee catches within the same sampling unit.
bumblebee_match=match(Mites2$UnitID, Bombi$UnitID)

for (j in seq_along(PitCatches)) {
  bee_count=Bombi[[PitCatches[j]]][bumblebee_match]
  bee_days=Bombi[[Pitfalls[j]]][bumblebee_match]

 # Exclude a mite trap only if a bumblebee was actually observed in valid trap
 # Missing bumblebee records are NOT recoded as zero.
  exclude=which(valid_trap(bee_count, bee_days) & bee_count > 0)

  Mites2[[PitCatches[j]]][exclude]=NA
  Mites2[[Pitfalls[j]]][exclude]=NA
}

Mites2=calculate_totals(Mites2)

#compile full
arth_raw_data2=arth_raw_data%>%
  filter(!HoyeTaxon%in%c("Acari", "Lycosidae"))%>%
  bind_rows(Mites2, Lycosids2)

arth_raw_data=arth_raw_data2

# Sanity checks: missing catch and missing effort must remain paired.
for (j in seq_along(PitCatches)) {
  counts <- arth_raw_data[[PitCatches[j]]]
  days <- arth_raw_data[[Pitfalls[j]]]

  stopifnot(
    identical(is.na(counts), is.na(days)),
    all(days[!is.na(days)] > 0),
    all(is.finite(days[!is.na(days)])),
    all(is.finite(counts[!is.na(counts)])),
    all(counts[!is.na(counts)] >= 0)
  )
}

stopifnot(
  identical(is.na(arth_raw_data$TotalCatch1), is.na(arth_raw_data$TrapDays)),
  all(arth_raw_data$TrapDays[!is.na(arth_raw_data$TrapDays)] > 0)
)

#save complete cleaned data, including unsampled censuses
#write.csv(arth_raw_data, file.path(dirname(file_path), "arth_dat_clean.csv"),
#           row.names = FALSE, na = "NA")

#START OF PLOT-YEAR-TAXON FILTERING#####
arth_dat=arth_raw_data%>%
  select(Plot.ID, Year, DOY, HoyeTaxon, CatchID, UnitID,
         TrapDays, TotalCatch1, CatchPerTrapDay)

# Remove Art1 (window trap), Art4 and Art6 (discontinuous opening).
# EXCLUDE entirely invalid censuses before calculating annual catches,
# selecting plot-years, conducting tests, or constructing model inputs.
# Keep true zero catches with valid positive effort.
arth_data=arth_dat %>%
  filter(!Plot.ID %in% c("Art1", "Art4", "Art6"),Year >= 1996,
    !is.na(Plot.ID), !is.na(Year), !is.na(DOY),valid_trap(TotalCatch1, TrapDays))

arth_plots=arth_data%>%group_by(HoyeTaxon, Year)%>%
  summarise(plot_ids=list(unique(Plot.ID)),
            n_plots=n_distinct(Plot.ID), .groups = "drop")

# Keep plot-years with >= 50 individuals and plot-taxon combinations
# with at least five qualifying years
arth_tot=arth_data%>%group_by(Plot.ID, Year, HoyeTaxon)%>%
  summarise(tot=sum_or_na(TotalCatch1), .groups = "drop") %>%
  filter(!is.na(tot), tot >= 50)%>%
  group_by(Plot.ID, HoyeTaxon)%>%
  mutate(nyr = n_distinct(Year))%>%
  ungroup()%>%
  filter(nyr >= 5)

arth_data50=arth_data%>%semi_join(arth_tot, by = c("Plot.ID", "Year", "HoyeTaxon"))

#HARTIGAN'S DIP TEST#####

# Calculate using only valid census observations
set.seed(123)

unimod_results=arth_data50%>%group_by(HoyeTaxon, Plot.ID, Year)%>%
  summarise(n_obs = sum(!is.na(TotalCatch1)),
    test = list( if (n_obs > 5) {
        tryCatch(dip.test(TotalCatch1[!is.na(TotalCatch1)],
            simulate.p.value = TRUE,B = 10000),error = function(e) NULL)} else { NULL}),.groups = "drop")%>%
  mutate(D_statistic = purrr::map_dbl(test, function(x) {
      if (is.null(x)) {NA} else {as.numeric(x$statistic)}}),
    p_value=map_dbl(test, function(x) {
      if (is.null(x)) {NA} else {x$p.value}}),
    unimodal = p_value > 0.05,
    Include = if_else(unimodal, 1L, 0L))%>%
  select(-test)%>%
  filter(Include == 1L)

arth_df=arth_data50%>%semi_join(unimod_results, by = c("HoyeTaxon", "Year", "Plot.ID"))%>%
  group_by(HoyeTaxon)%>%mutate(plot_id = dense_rank(Plot.ID))%>%ungroup()

arth_df$yearc=as.integer(factor(arth_df$Year))
arth_df$DOYs=as.numeric(scale(arth_df$DOY, center = TRUE, scale = TRUE))
arth_df$DOYsqs=arth_df$DOYs^2

#checks for:
# No artificial 0.001 sampling effort is added.
# Only observations with observed counts and positive effort enter
# arth_df, so invalid observations cannot enter the likelihood when
# this object is used to construct the Stan data.

stopifnot(
  all(valid_trap(arth_df$TotalCatch1, arth_df$TrapDays)),
  all(is.finite(arth_df$TrapDays)),
  all(is.finite(arth_df$TotalCatch1)),
  all(arth_df$TotalCatch1 >= 0)
)

#save data
#write.csv(arth_df, "arth_datA.csv")
