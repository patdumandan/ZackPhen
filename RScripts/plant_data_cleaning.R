#plants
require(tidyr)
require(dplyr)
require(lubridate)

#data####
file_path="C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\data\\raw"

###cassiope####
cas_name=paste(file_path, '\\Cassiope phenology_10.17897_X0MY-K003_data','.txt', sep = '')
cas_dat=read.csv(cas_name, header=T, sep='\t',  stringsAsFactors = F)

cas_dat$Date=as.POSIXct(cas_dat$Date, tz="GMT", format = "%Y-%m-%d")

cas_dat_raw=cas_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Cassiope")%>%
  mutate(DOY=yday(Date))%>%
  select(-Field_remarks, -General_remarks)%>%
  filter(Plot%in%c("Cas1", "Cas2", "Cas3", "Cas4"))

###dryas####
dry_name=paste(file_path, '\\Dryas phenology_10.17897_JSQ7-6355_data','.txt', sep = '')
dry_dat=read.csv(dry_name, header=T, sep='\t',  stringsAsFactors = F)

dry_dat$Date=as.POSIXct(dry_dat$Date, tz="GMT", format = "%Y-%m-%d")

dry_dat_raw=dry_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Dryas")%>%
  mutate(DOY=yday(Date))%>%
  select(-Field_remarks, -General_remarks)%>%
  filter(Plot%in%c("Dry1", "Dry2", "Dry3", "Dry4", "Dry5", "Dry6"))

###papaver####
pap_name=paste(file_path, '\\Papaver phenology_10.17897_NK32-H804_data','.txt', sep = '')
pap_dat=read.csv(pap_name, header=T, sep='\t',  stringsAsFactors = F)

pap_dat$Date=as.POSIXct(pap_dat$Date, tz="GMT", format = "%Y-%m-%d")

pap_dat_raw=pap_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Papaver")%>%
  mutate(DOY=yday(Date))%>%
  select(-Field_remarks, -General_remarks)%>%
  filter(Plot%in%c("Pap1", "Pap2", "Pap3", "Pap4"))

###salix####
sal_name=paste(file_path, '\\Salix phenology_10.17897_NS7W-JT18_data','.txt', sep = '')
sal_dat=read.csv(sal_name, header=T, sep='\t',  stringsAsFactors = F)

sal_dat$Date=as.POSIXct(sal_dat$Date, tz="GMT", format = "%Y-%m-%d")

sal_dat_raw=sal_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Salix")%>%
  mutate(DOY=yday(Date))%>%
  select(-Field_remarks, -General_remarks)%>%
  filter(Plot%in%c("Sal1", "Sal2", "Sal3", "Sal4", "Sal5", "Sal6", "Sal7"))

###saxifraga####
sax_name=paste(file_path, '\\Saxifraga phenology_10.17897_YXH1-ZB25_data','.txt', sep = '')
sax_dat=read.csv(sax_name, header=T, sep='\t',  stringsAsFactors = F)

sax_dat$Date=as.POSIXct(sax_dat$Date, tz="GMT", format = "%Y-%m-%d")

sax_dat_raw=sax_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Saxifraga")%>%
  mutate(DOY=yday(Date))%>%
  select(-General_remarks)%>%
  filter(Plot%in%c("Sax1", "Sax2", "Sax3"), month<8)

###silene####
sil_name=paste(file_path, '\\Silene phenology_10.17897_6GVG-QH42_data','.txt', sep = '')
sil_dat=read.csv(sil_name, header=T, sep='\t',  stringsAsFactors = F)

sil_dat$Date=as.POSIXct(sil_dat$Date, tz="GMT", format = "%Y-%m-%d")

sil_dat_raw=sil_dat%>%
  mutate(year=year(Date), month=month(Date), dia=day(Date), species="Silene")%>%
  mutate(DOY=yday(Date))%>%
  select(-General_remarks, -Field_remarks)%>%
  filter(Plot%in%c("Sil1", "Sil2", "Sil3", "Sil4"))

#all plants####
plant_dat_raw=vctrs::vec_rbind(sil_dat_raw, sax_dat_raw, sal_dat_raw, pap_dat_raw, dry_dat_raw, cas_dat_raw)

#(C): Missing-value and validity rules (mirrors arthropod_data_cleaning_v2.R)
# 1. -9999, -999 and blanks are missing (NA) and are never turned into 0.
# 2. A section-date (one raw row) is valid only if every stage of that species
#    was observed and is >= 0. Salix needs Buds, Male_flowers, Female_flowers and
#    Seed_hairs, so Salix rows with no male count are dropped.
# 3. Plot-date totals are summed over valid sections only. A plot-date with no
#    valid section is dropped before the dip test and the models.
# 4. A 0 is kept only when it was actually counted (a real zero).
stage_cols=c("Buds", "Flowers", "Senescent", "Male_flowers", "Female_flowers", "Seed_hairs")

plant_dat_raw=plant_dat_raw%>%
  mutate(across(all_of(stage_cols), ~ ifelse(.x %in% c(-9999, -999), NA, .x)))

plant_dat_clean=plant_dat_raw%>%
  filter(!year<1996, month%in%c(6:8))%>% #June to August only
  mutate(
    valid_section = if_else(
      species=="Salix",
      !is.na(Buds) & !is.na(Male_flowers) & !is.na(Female_flowers) & !is.na(Seed_hairs) &
        Buds>=0 & Male_flowers>=0 & Female_flowers>=0 & Seed_hairs>=0,
      !is.na(Buds) & !is.na(Flowers) & !is.na(Senescent) &
        Buds>=0 & Flowers>=0 & Senescent>=0),
    tot_flower = if_else(species=="Salix", Male_flowers + Female_flowers, Flowers),
    tot_bud = Buds,
    tot_senescent = if_else(species=="Salix", Seed_hairs, Senescent))%>%
  filter(valid_section)%>% #invalid section-dates are removed, not set to 0
  select(Plot, Section, year, Date, month, dia, species, DOY, tot_flower, tot_bud, tot_senescent)

#data reshaping####
plant_dat=plant_dat_clean%>%
  group_by(Plot,species, year, DOY, Date)%>%summarise(tot_buds=sum(tot_bud),
                                                tot_flowers=sum(tot_flower),
                                                tot_sen=sum(tot_senescent),
                                                n_sections=n(), .groups="drop")

#5. checks: no NA, negative or fractional counts left
stopifnot(!anyNA(plant_dat[, c("tot_buds", "tot_flowers", "tot_sen")]),
          all(plant_dat$tot_buds>=0), all(plant_dat$tot_flowers>=0), all(plant_dat$tot_sen>=0),
          all(plant_dat$tot_buds%%1==0), all(plant_dat$tot_flowers%%1==0), all(plant_dat$tot_sen%%1==0))

#to be used later to remove years where not enough plots have estimated curves
plot_ct=plant_dat%>%group_by(species) %>%
  summarise(nplot = n_distinct(Plot), .groups = "drop")

#data checks###

#include only plots and years that pass Hartigan's dip test for unimodality
library(diptest)

dip_results <- plant_dat %>%
  group_by(species, Plot, year) %>%
 # filter(
 #  #   mean(tot_buds == 0, na.rm = TRUE) <= 0.25,
 #   mean(tot_flowers == 0, na.rm = TRUE) <= 0.1)%>%
 #  #   mean(tot_sen == 0, na.rm = TRUE) <= 0.25
 #  # ) %>%
  summarise(
    D_statistic_buds = if (length(unique(tot_buds)) > 3) {
      tryCatch(dip.test(tot_buds)$statistic, error = function(e) NA)
    } else NA,
    p_value_buds = tryCatch(dip.test(tot_buds)$p.value, error = function(e) NA),
    D_statistic_flowers = if (length(unique(tot_flowers)) > 3) {
      tryCatch(dip.test(tot_flowers)$statistic, error = function(e) NA)
    } else NA,
    p_value_flowers = tryCatch(dip.test(tot_flowers)$p.value, error = function(e) NA),
    D_statistic_senescent = if (length(unique(tot_sen)) > 3) {
      tryCatch(dip.test(tot_sen)$statistic, error = function(e) NA)
    } else NA,
    p_value_senescent = tryCatch(dip.test(tot_sen)$p.value, error = function(e) NA),
    n = n(), # p <0.05 multimodality, p>0.05 unimodal
    .groups = "drop"
  ) %>%
  mutate(
    unimodal_buds = ifelse(is.na(p_value_buds), NA, p_value_buds > 0.05),
    unimodal_flowers = ifelse(is.na(p_value_flowers), NA, p_value_flowers > 0.05),
    unimodal_senescent = ifelse(is.na(p_value_senescent), NA, p_value_senescent > 0.05),
    all_D_stats_present = !is.na(D_statistic_buds) & #to remove those not estimated
      !is.na(D_statistic_flowers) &
      !is.na(D_statistic_senescent),
    Include= ifelse(all_D_stats_present & unimodal_flowers==TRUE, 1, 0))

include_dat=dip_results%>%filter(Include==1)%>%
  group_by(species, year) %>%
  summarise(n_plots_included = n_distinct(Plot), .groups = "drop")%>%
  left_join(plot_ct)%>%
  mutate( #remove rows if not enough plots have enough samples to estimate curve
    frac_sampled = n_plots_included / nplot,
    pass_50pct = frac_sampled >= 0.5)%>%
  filter(pass_50pct == TRUE)

plant_df=plant_dat%>%
  semi_join(include_dat, by=c("species", "year"))

plant_datA <- plant_df %>%
  mutate(
    tot_F = tot_flowers,
    tot_NF = tot_buds + tot_sen
  ) %>%
  group_by(species) %>%
  mutate(plot_id = dense_rank(Plot)) %>% #to create species-specific plot ID
  ungroup()

#treat year as category for random effects
#plant_datA$yearc = as.factor(plant_datA$year)

#standardize variables
plant_datA$DOYs = scale(plant_datA$DOY, center = TRUE, scale = TRUE)[,1]
plant_datA$DOYsqs=plant_datA$DOYs^2

#polynomial term for DOY, no need to standardize to avoid distortion of polynomial relationship,
#and interfere interpretability of interaction terms

write.csv(plant_datA, "plant_datA.csv")
