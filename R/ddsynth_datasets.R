# ddsynth_datasets.R
# 
# Built-in incubation period datasets for use with the ddsynth package.
#
# Each dataset contains summary statistics (central measure, variability, 
# and sample size) or frequency/interval-censored observations extracted from
# published epidemiological studies for a given pathogen. Data are organised
# as named lists (d1, d2, ...) within a per-pathogen list object.
#
# Supported summary types:
#   - Median + range (min/max)
#   - Median + IQR (Q1/Q3)
#   - Mean + standard deviation (sd)
#   - Frequency table (freq_value, freq_count)
#   - Interval-censored frequency table (freq_lower, freq_upper, freq_count)
#
# Underlying data are drawn from systematic reviews conducted by the
# Pathogen Epidemiology Review Group (PERG) at Imperial College London:
#   https://www.imperial.ac.uk/mrc-global-infectious-disease-analysis/related-initiatives/perg/ 
# for WHO priority pathogens, and from the broader literature for other pathogens, 
# utilising systematic reviews where available, and individual studies otherwise. 
#
# Each entry includes a 'source' field citing the original publication in the
# format: "Surname (year), doi: doi.org/DOI"
# 


# Line-list fields for cases exposed on whole days `first` to `last` and falling
# ill on day `onset`. A window of several days runs from the start of its first
# day to the end of its last, and no exposure can follow onset. Single days stay
# points, which the likelihood treats as rounded.
.exposure_days <- function(first, last, onset, freq_count = rep(1L, length(first))) {
  several <- last > first
  list(expo_lower  = ifelse(several, first - 0.5, first),
       expo_upper  = ifelse(several, pmin(last + 0.5, onset), last),
       event_lower = onset,
       event_upper = onset,
       freq_count  = freq_count)
}


# Nipah -------------------------------------------------------------------

# One dataset per outbreak or cluster of transmission, so that no patient is
# counted twice across papers. Starting point is the PERG Nipah Systematic Review
# (currently available as a pre-print), https://doi.org/10.64898/2026.03.19.26348815
# Malaysia is in datasets_sensitivity.

datasets_Nipah <- list(
  d1 = list(median = 10.0, min =  9.0, max = 12.0, n =  4, subgroup = 'Bangladesh', country = 'Bangladesh',  source = "Rahman (2012), doi: 10.1089/vbz.2011.0656"),
  d2 = list(median =  4.0, min =  2.0, max =  7.0, n =  6, subgroup = 'Bangladesh', country = 'Bangladesh',  source = "Rahman (2012), doi: 10.1089/vbz.2011.0656"),
  d3 = list(        # Kerala 2018
    freq_value = c(6, 7, 8, 9, 10, 11, 12, 13, 14),
    freq_count = c(2, 2, 3, 4,  1,  6,  1,  1,  2),
    country = 'India',
    source  = "Pallivalappil (2020), doi: 10.4103/jgid.jgid_4_19"
  ),
  d4 = list(median =  8.0, min =  3.0, max = 20.0, n = 15, country = 'Philippines', source = "Ching (2015), doi: 10.3201/eid2102.141433"),
  # Person-to-person transmission, days since onset in the infector (Figure S1).
  # Two cases with gaps between their exposure days are given one window.
  d5 = c(.exposure_days(        # 2004 outbreak, infectors 1 to 5
      first = c( 1,  7,  1,  1,  1,  1,  1,  1,  1,  1,  1,  2,  6,  6,  6,  6,  4,  4,  4,  6),
      last  = c(10,  8,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  6,  4,  5,  5,  7),
      onset = c(15, 14, 11, 13, 13, 14, 14, 14, 14, 14, 15,  8, 12, 13, 14, 17, 13, 14, 14, 16)),
    list(country = 'Bangladesh', subgroup = 'Bangladesh', source = "Nikolay (2019), doi: 10.1056/NEJMoa1805376")),
  d6 = c(.exposure_days(        # 2007 to 2014, infectors 6 to 19
      first = c( 1,  1,  2,  2,  5,  5,  1,  2,  2,  5,  5,  1,  2,  5,  5,  1,  5,  1,  1,  1,
                 1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  3,  1,  1),
      last  = c( 6,  6,  3,  6,  6,  5,  5,  6,  6,  6,  6,  5,  5,  5,  5,  5,  5,  7,  7,  7,
                 6,  9,  6,  7,  5,  7,  1,  5,  4,  2,  4,  4,  1),
      onset = c(16, 15, 14, 19, 16, 14, 14, 15, 16, 15, 14, 16,  7, 13, 13,  8, 17,  9, 11, 11,
                15, 10, 14, 10, 11, 15, 15, 13, 16, 13, 16, 16, 13)),
    list(country = 'Bangladesh', subgroup = 'Bangladesh', source = "Nikolay (2019), doi: 10.1056/NEJMoa1805376")),
  d7 = list(        # Nadia 2007
    freq_value = c(12, 14),
    freq_count = c( 2,  2),
    country = 'India',
    source  = "Arankalle (2011), doi: 10.3201/eid1705.100968"
  ),
  d8 = c(.exposure_days(        # Siliguri 2001, days since 31 December 2000 (Figure 2)
      first = c(14, 22, 20, 20, 20, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34, 34),
      last  = c(32, 23, 24, 24, 24, 35, 35, 38, 38, 38, 38, 38, 38, 38, 38, 38),
      onset = c(32, 31, 31, 32, 33, 45, 46, 43, 45, 46, 47, 48, 49, 50, 51, 54),
      freq_count = c( 1,  2,  1,  4,  1,  1,  1,  1,  4,  8,  5,  3,  1,  6,  2,  1)),
    list(country = 'India', source = "Harit (2006), Indian J Med Res 123:553-560, PMID: 16783047")),
  # Sequenced cases 2012 to 2023, 35 of 38 from raw date palm sap. Table 4,
  # overall column, five of 38 values missing.
  d9 = list(median = 8.0, Q1 = 5.0, Q3 = 11.0, n = 33, subgroup = 'Bangladesh', country = 'Bangladesh', source = "Satter (2025), doi: 10.1016/j.ijid.2025.108010"),
  d10 = list(  # Kozhikode 2023, hospital contacts of the primary case on 29 August
    freq_value = c(8, 10, 13),
    freq_count = c(1,  1,  1),
    country = 'India',
    source = "Anoop Kumar (2024), doi: 10.1002/jmv.29559"
  )
)


# MVD ---------------------------------------------------------------------

# Underlying data based on PERG MVD Systematic Review, published in the Lancet ID
# https://doi.org/10.1016/S1473-3099(23)00515-7

datasets_MVD <- list(         # Marburg Virus Disease
  d1 = list(median =  7.0, min =  2.0, max = 13.0, n = 18, country = 'Mixed', source = "Pavlin (2014), doi: 10.1186/1756-0500-7-906"),
  d2 = list(median = 10.0, Q1  =  8.0, Q3  = 13.0, n = 66, country = 'Rwanda',   source = "Nsanzimana (2025), doi: 10.1056/NEJMoa2415816")
)


# EVD ---------------------------------------------------------------------

# Underlying data based on PERG EVD Systematic Review, published in the Lancet ID
# https://doi.org/10.1016/S1473-3099(24)00374-8

datasets_EVD <- list(         # Ebola Virus Disease
  d1  = list(median =  7.0, min =  2.0, max = 20.0, n =  116, country = 'Uganda',       subgroup = 'non-West Africa', source = "Wamala (2010), doi: 10.3201/eid1607.091525"),
  d2  = list(median =  6.0, min =  1.0, max = 16.0, n =   24, country = 'Uganda',       subgroup = 'non-West Africa', source = "Francesconi (2003), doi: 10.3201/eid0911.030339"),
  d3  = list(mean   =  9.2, sd  =  6.7,             n =   49, country = 'Sierra Leone', subgroup = 'West Africa',     source = "Yan (2015), doi: 10.1007/s10096-015-2457-z"),
  d4  = list(mean   =  8.6, sd  =  6.1,             n =   31, country = 'Sierra Leone', subgroup = 'West Africa',     source = "Xu (2016), doi: 10.1016/j.ajic.2016.04.216"),
  d5  = list(mean   =  9.5, sd  =  4.0,             n =   76, country = 'Sierra Leone', subgroup = 'West Africa',     source = "Muoghalu (2017), doi: 10.3389/fpubh.2017.00160"),
  d7  = list(mean   =  9.9, sd  =  5.5,             n =  152, country = 'Guinea',       subgroup = 'West Africa',     source = "Faye (2015), doi: 10.1016/S1473-3099(14)71075-8"),
  d8  = list(mean   =  9.7, sd  =  3.7,             n =    8, country = 'Sierra Leone', subgroup = 'West Africa',     source = "Ajelli (2015), doi: 10.1186/s12916-015-0524-z"),
  #d9  = list(mean   =  9.3, sd  =  7.3,             n =   20, country = 'Nigeria',      subgroup = 'non-West Africa', source = "Chan (2020), doi: 10.1098/rsif.2020.0498"),
  d9  = list(freq_value=c(8,9,12), 
             freq_count=c(2,1,1),
             country = 'Nigeria',      
             subgroup = 'non-West Africa', 
             source = "Chan (2020), doi: 10.1098/rsif.2020.0498"),
  #d10 = list(        # West Africa 2014 -- remove all of West Africa outbreak as we have the individual countries below
  #  # n defaults to sum(freq_count) = 143
  #  freq_value = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10,
  #                 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
  #                 21, 22, 23, 25, 27, 30, 32, 35, 38, 42),
  #  freq_count = c( 1,  2,  4,  6,  8,  9, 10, 11, 12, 13,
  #                 11, 10,  8,  7,  5,  4,  3,  3,  2,  2,
  #                  2,  1,  1,  1,  1,  1,  1,  1,  1,  1),
  #  country = 'Mixed',
  #  subgroup = 'West Africa', 
  #  source     = "WHO Ebola Response Team (2014), doi: 10.1056/NEJMoa1411100"
  #),
  # Supplement Table S1, observed delay in confirmed and probable cases with a
  # single day of exposure, to 25 November 2014. Replaces Table 2 of the 2014
  # paper (10.1056/NEJMoa1411100), whose cases it contains. Patients with
  # several exposure days (Figure 3 of the 2014 paper) are in datasets_sensitivity.
  # The hospital series d3, d4, d5, d7 and d8 may share patients with these counts.
  d11 = list(median =  9.0, Q1  =  4.0, Q3  = 17.0, n =   49, country = 'Guinea',       subgroup = 'West Africa',     source = "WHO Ebola Response Team (2015), doi: 10.1056/NEJMc1414992, Table S1"),
  d12 = list(median =  9.0, Q1  =  5.0, Q3  = 13.0, n =  957, country = 'Liberia',      subgroup = 'West Africa',     source = "WHO Ebola Response Team (2015), doi: 10.1056/NEJMc1414992, Table S1"),
  d13 = list(median =  9.0, Q1  =  5.0, Q3  = 13.0, n =  792, country = 'Sierra Leone', subgroup = 'West Africa',     source = "WHO Ebola Response Team (2015), doi: 10.1056/NEJMc1414992, Table S1"),

  d14 = list(median =  6.0, Q1  =  5.0, Q3  =  8.0, n =   63, country = 'Uganda',       subgroup = 'non-West Africa', source = "Kabami (2024), doi: 10.1016/S2214-109X(24)00260-2"),   # Sudan virus
  d15 = list(  # Bundibugyo virus, single one-day contact. Authors call 27 days a possible outlier.
    freq_value = c( 2,  5, 27),
    freq_count = c( 1,  1,  1),
    country = 'Democratic Republic of the Congo',
    subgroup = 'non-West Africa',
    source = "Kratz (2015), doi: 10.1371/journal.pone.0129333"
  ),
  d16 = list(  # Kikwit 1995, five health care workers with contact of at most one day.
               # Printed are mean 6.2 and range 5 to 8, which leave a median of 5 or 6.
    median = 6, min = 5, max = 8, n = 5,
    country = 'Democratic Republic of the Congo',
    subgroup = 'non-West Africa',
    source = "Bwaka (1999), doi: 10.1086/514308"
  )
)


# Lassa -------------------------------------------------------------------

# Underlying data based on PERG Lassa Fever Systematic Review, published in the Lancet Global Health
# https://doi.org/10.1016/S2214-109X(24)00379-6

datasets_Lassa <- list(           # Lassa Fever
  d1 = list(
    # n defaults to sum(freq_count) = 15
    freq_lower = c( 1,  2,  2,  3,  4,  6,  7,  8, 10, 11),
    freq_upper = c(12, 13, 17, 18, 19, 13, 22, 12, 10, 15),
    freq_count = c( 1,  1,  1,  2,  2,  2,  1,  2,  1,  2),
    country = "Nigeria",
    source     = "Carey (1972), doi: 10.1016/0035-9203(72)90271-4"
  ),

  d2 = list(  # one operation on 4 November 2019 to first symptoms
    freq_value = c( 6,  7, 12),
    freq_count = c( 1,  1,  2),
    country = "Sierra Leone",
    source = "Njuguna (2022), doi: 10.1016/j.ijid.2022.02.020"
  ),
  d3 = list(  # theatre staff, operation to first symptoms. Five became ill 6 to 9
              # days after one operation. A surgeon with two exposures is left out.
    freq_lower = c(16, 11,  6),
    freq_upper = c(16, 11,  9),
    freq_count = c( 1,  1,  5),
    country = "Nigeria",
    source = "Dongo (2013), doi: 10.1186/1743-422X-10-123"
  ),
  d4 = list(  # derived from dates in the text, operation on 25 February 1989.
              # The exposure day of one nurse is presumed.
    freq_value = c( 6, 10),
    freq_count = c( 2,  2),
    country = "Nigeria",
    source = "Fisher-Hoch (1995), doi: 10.1136/bmj.311.7009.857"
  ),

  d5 = list(  # Jos 1969. Case 2 exposed on 25 to 26 January, ill on 3 February.
              # Case 3 nursed case 2 and assisted at her autopsy, authors give 7 to 17 days.
    freq_lower = c( 8,  7),
    freq_upper = c( 9, 17),
    freq_count = c( 1,  1),
    country = "Nigeria",
    source = "Frame (1970), doi: 10.4269/ajtmh.1970.19.670"
  ),
  d6 = list(  # Conakry 2022. Exposure to the primary case 23 to 25 July, all six ill on 5 August.
    freq_lower = c(11),
    freq_upper = c(13),
    freq_count = c( 6),
    format_group = "I",   # six people with one shared window, not a reported range
    country = "Guinea",
    source = "Annibaldis (2026), doi: 10.1093/infdis/jiag229"
  ),
  d7 = list(  # theatre and emergency staff, index case seen and operated on 28 December 2017.
              # One delay is stated, three come from the onset dates in the text.
    freq_value = c( 6,  8, 12),
    freq_count = c( 2,  1,  1),
    country = "Nigeria",
    source = "Dan-Nwafor (2019), doi: 10.1016/j.ijid.2019.03.030"
  )
)


# SARS --------------------------------------------------------------------

# Underlying data based on PERG SARS Systematic Review, published in the Lancet Microbe
# https://doi.org/10.1101/2024.08.13.24311934
# Frequency tables have been extracted from studies with 10 or more patients only (as reported in the paper, though might be less as usuable incubation period data)

datasets_SARS <- list(            # Severe Acute Respiratory Syndrome (SARS-CoV-1)
  d1  = list(mean   =  5.9, sd  =  3.5,             n = 96,  subgroup = "China", country = "China", source = "Wu (2003)"),
  # d2 (Virlogeux 2015) is removed, its mean and SD are those of a fitted lognormal, not of the sample
  d3  = list(median =  4.0, min =  2.0, max = 10.0, n =  42, subgroup = "Canada", country = "Canada", source = "Varia (2003)"),
  # d4 (Wong 2004 summary) is removed, the same 11 students are d21
  d5  = list(median =  5.0, min =  1.0, max = 15.0, n =   7, subgroup = "Canada", country = "Canada", source = "Scales (2003), doi: 10.3201/eid0910.030525"),
  # d6 (Meltzer 2004 summary) is removed, the same 19 people are d17
  # d7 (McBryde 2006) is removed, its mean is a Bayesian estimate, not a sample mean
  # d8 (Liu 2016) moved to datasets_sensitivity$SARS
  d9  = list(median =  6.0, min =  2.0, max = 16.0, n = 138, subgroup = "Hong Kong", country = "Hong Kong", source = "Lee (2003), doi: 10.1056/NEJMoa030685"),
  d10 = list(median =  4.0, min =  2.0, max =  8.0, n =   7, subgroup = "Singapore", country = "Singapore", source = "Hsu (2003), doi: 10.3201/eid0906.030264"),
  d11 = list(median =  7.0, min =  4.0, max = 12.0, n =  13, subgroup = "Singapore", country = "Singapore", source = "Hsu (2003), doi: 10.3201/eid0906.030264"),
  d12 = list(mean   =  5.1, sd  =  2.2,             n =  50, subgroup = "Singapore", country = "Singapore", source = "Goh (2006)"),
  d13 = list(median =  4.0, min =  3.0, max =  6.0, n =  32, subgroup = "Taiwan", country = "Taiwan", source = "Chen (2003), doi: 10.1001/archotol.129.11.1157"),
  d14 = list(median =  6.0, Q1  =  3.0, Q3  = 10.0, n = 144, subgroup = "Canada", country = "Canada", source = "Booth (2003), doi: 10.1001/jama.289.21.JOC30885"),
  d15 = list(mean   =  4.0, sd  =  3.0,             n =   4, subgroup = "Canada", country = "Canada", source = "Avendano (2003)"),
  d16 = list(mean   =  3.5, sd  =  3.0,             n =  10, subgroup = "Canada", country = "Canada", source = "Avendano (2003)"),
  d17 = list(
    freq_lower = c( 2,  1,  1,  1,  1,  3,  3,  1,  1,  2,  6,  2,  1,  5,  5,  1,  2,  13,  7),
    freq_upper = c(12,  4,  4, 11, 14,  3, 10,  6,  2,  2,  6,  6, 11, 11, 11,  5,  7,  18, 12),
    freq_count = c( 1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,   1,  1),
    country = "Mixed", 
    source     = "Meltzer (2004), doi: 10.3201/eid1002.030426"
  ),
  d18 = list(
    # Note: four cases have freq_lower = 0 (unknown exposure start).
    freq_lower = c( 2.5,  4.5,  0,    0.5,  5.5,  2.5,  1.5,  3.5,  7.5,  1.5,  2.5,  7.5,  4.5,  4.5,  3.5,
                    0.5,  0.5,  2.5,  2.5,  0,    2.5,  0,   11.5,  0.5,  0.5,  1.5,  5.5,  3.5,  2.5, 12.5,
                    1.5,  8.5,  7.5,  1.5,  5.5,  4.5,  3.5,  1.5,  0.5,  0.5,  3.5,  7.5,  5.5,  2.5,  1.5,
                    1.5,  0.5,  1.5,  1.5,  1.5,  0.5,  8.5,  0.5,  0,    2.5,  5.5,  9.5,  2.5,  7.5,  4.5,
                    3.5,  1.5,  3.5,  3.5,  3.5,  4.5,  0.5),
    freq_upper = c( 6.5,  7.5,  2.5,  3.5,  6.5,  5.5,  4.5,  5.5, 11.5,  4.5,  5.5, 12.5,  5.5,  5.5,  6.5,
                    1.5,  4.5,  4.5,  4.5,  1.5,  4.5,  4.5, 13.5,  2.5,  1.5,  2.5, 10.5,  5.5,  4.5, 14.5,
                    6.5, 11.5,  9.5,  2.5,  7.5,  9.5,  7.5,  2.5,  4.5,  1.5,  4.5,  8.5,  6.5,  7.5,  2.5,
                    2.5,  1.5,  2.5,  2.5,  3.5,  1.5, 12.5,  1.5,  4.5,  4.5,  6.5, 10.5,  3.5,  8.5,  7.5,
                    5.5,  5.5,  8.5,  7.5,  7.5,  9.5,  3.5),
    freq_count = rep(1, 67),
    subgroup = "Hong Kong", 
    country = "Hong Kong", 
    source     = "Farewell (2005), doi: 10.1002/sim.2206"
  ),
  d19 = list(
    freq_value = c( 3, 4, 5, 7, 8),
    freq_count = c( 5, 5, 3, 1, 1),
    subgroup = "Singapore", 
    country = "Singapore", 
    source     = "Chow (2004), doi: 10.1136/bmj.37939.465729.44"
  ),
  d20 = list(
    freq_value = c( 2,  3, 4, 5, 6, 8),
    freq_count = c( 1, 10, 5 ,3, 2, 1),
    subgroup = "China",
    country = "China", 
    source     = "Olsen (2003), doi: 10.1056/NEJMoa031349"
  ),
  d21 = list(
    freq_value = c( 2, 3, 4, 5, 6),
    freq_count = c( 3, 3, 2, 2, 1),
    subgroup = "Hong Kong", 
    country = "Hong Kong", 
    source     = "Wong (2004), doi: 10.3201/eid1002.030452"
  ),
  d22 = list(
    freq_lower = c( 4, 7, 6, 1, 3, 5, 10 ),
    freq_upper = c( 4, 7, 7, 5, 7, 6, 12 ),
    freq_count = c( 1, 1, 1, 1, 2, 1, 1),
    subgroup = "Canada", 
    country = "Canada", 
    source     = "Dwosh (2003), PMID: 12771070"
  ),
  # Table 1, Europe row. The other rows of the table repeat studies held here.
  d23 = list(median = 7.0, min = 5.0, max = 10.0, n = 5, subgroup = "Europe", country = "Mixed",
             source = "WHO (2003), WHO/CDS/CSR/GAR/2003.11")
)


# MERS --------------------------------------------------------------------

# Underlying databased on PERG MERS Systematic Review (currently unpublished)

datasets_MERS <- list(            # Middle East Respiratory Syndrome (MERS-CoV)
  d1  = list(median = 7.00, Q1  = 5.0, Q3  = 10.0, n =  73, subgroup = 'Republic of Korea', country = 'Republic of Korea', source = "Cho (2016), doi: 10.1016/S0140-6736(16)30623-7"),
  # For d2 and d3, 23 of the 25 cases have a known incubation period (Table 2). The
  # paper does not give the split, so one case is taken off each hospital.
  d2  = list(median = 8.00, Q1  = 6.5, Q3  = 10.5, n =  13, subgroup = 'Republic of Korea', country = 'Republic of Korea', source = "Nam (2017), doi: 10.1016/j.ijid.2017.02.008"),
  d3  = list(median = 4.00, Q1  = 3.0, Q3  =  8.0, n =  10, subgroup = 'Republic of Korea', country = 'Republic of Korea', source = "Nam (2017), doi: 10.1016/j.ijid.2017.02.008"),
  d4  = list(mean   = 6.27, sd  = 4.35,            n =  18, subgroup = 'Saudi Arabia', country = 'Saudi Arabia',      source = "Al-Jasser (2019), doi: 10.1016/j.jiph.2018.09.008"), 
  # d5, d6, d7 (Kim 2015, Kim 2016, Park 2015) are removed, their patients are in the national line list d11
  # d8, d9 (Liu 2016) moved to datasets_sensitivity$MERS
  d10 = list(      # Saudi Arabia
    freq_lower = c( 1, 1, 1, 1,  1, 2, 3, 4, 5, 6, 7, 8,  8, 9, 11, 14 ),
    freq_upper = c( 1, 4, 5, 6, 10, 2, 3, 8, 8, 6, 7, 8, 12, 9, 19, 14 ),
    freq_count = c( 1, 1, 2, 2,  1, 1, 6, 1, 1, 1, 1, 1,  1, 1,  1,  1 ),
    subgroup = 'Saudi Arabia', 
    country = 'Saudi Arabia', 
    source     = "Assiri (2013), doi: 10.1056/NEJMoa1306742"
  ),
  d11 = list(      # South Korea
    # Technical Appendix 1, 44 of the 109 patients with a known exposure window.
    # Left out are the Samsung Medical Center cases (in d1), the Daejeon cases
    # (in d2, d3) and 7 cases whose hospital could not be established.
    freq_lower = c( 0,  0,  0,  0,  1,  3,  3,  3,  4,  4,  4,  4,  5,  5,  5,  6,
                    6,  6,  7,  8,  8,  8,  9,  9, 10, 10, 11, 12, 12, 12, 13, 15 ),
    freq_upper = c( 0,  6, 12, 15,  3,  3,  5,  8,  4,  5,  6, 14,  5,  6,  7,  6,
                    7,  8,  9,  8, 10, 11,  9, 10, 10, 12, 12, 14, 21, 27, 13, 17 ),
    freq_count = c( 1,  1,  1,  1,  1,  2,  3,  1,  1,  1,  3,  1,  1,  1,  1,  1,
                    1,  2,  2,  3,  1,  1,  1,  2,  2,  2,  1,  1,  1,  1,  1,  1 ),
    subgroup = 'Republic of Korea', 
    country = 'Republic of Korea',
    source     = "Virlogeux (2016), doi: 10.3201/eid2203.151437"
  ),
  d12 = list(      # secondary cases of travellers, UK, France, Italy, Tunisia (appendix Table S2)
    freq_lower = c( 1,  3,  3,  4,  6,  9),
    freq_upper = c( 4,  3,  4,  4,  9, 12),
    freq_count = c( 1,  1,  1,  2,  1,  1),
    country = 'Mixed',
    source     = "Cauchemez (2014), doi: 10.1016/S1473-3099(13)70304-9"
  ),
  d13 = list(      # Abu Dhabi 2014, health care workers with one day of contact (Figure 2)
    freq_value = c( 3,  4,  5),
    freq_count = c( 2,  2,  1),
    country = 'United Arab Emirates',
    source     = "Hunter (2016), doi: 10.3201/eid2204.151615"
  )
)


# Zika --------------------------------------------------------------------

# Underlying data based on PERG Zika Systematic Review, published in Nature Health
# https://doi.org/10.1038/s44360-025-00051-4

datasets_Zika <- list(            # Zika Virus Disease
  d1  = list(median = 6, min = 2, max = 10, n =  111, country = "India", source = "Sharma (2019), doi: 10.4103/INJMS.INJMS_65_19"),
  d2  = list(
    # n defaults to sum(freq_count) = 15
    freq_lower = c( 3,  3,  7,  1,  5,  4,  3,  3,  4,  1,  5,  0,  2,  1,  0,  0,  1,  0,  0,  5,  0,  0,  0,  0),
    freq_upper = c( 4, 12, 21, 18, 30, 29, 11, 18, 17, 185, 16, 10,  9, 24,  9, 30,  9, 77, 35, 28, 12, 16, 13, 20),
    freq_count = c( 1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  2),
    country    = "Mixed",
    source     = "Lessler (2016), doi: 10.2471/BLT.16.174540"
  )
)


# Measles -----------------------------------------------------------------

# Underlying data based on PHAC Measles Systematic Review, currently unpublished

datasets_Measles <- list(         # Measles
  d1  = list(
    # n defaults to sum(freq_count) = 116
    freq_value = c( 6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 25),
    freq_count = c( 1,  5,  7,  9, 17, 18, 16,  6,  8, 10,  7,  1,  2,  4,  4,  1),
    country = 'United Kingdom',
    source     = "Goodall (1931), pmc.ncbi.nlm.nih.gov/articles/PMC2313398/"   # historical BMJ article
  ),
  d2  = list(
    # n defaults to sum(freq_count) = 26
    freq_value = c( 7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 25),
    freq_count = c( 1,  1,  2,  3,  3,  5,  1,  1,  3,  1,  1,  2,  1),
    country = 'United Kingdom',
    source     = "Goodall (1931), pmc.ncbi.nlm.nih.gov/articles/PMC2313398/"   # historical BMJ article
  ),
  d3  = list(
    # n defaults to sum(freq_count) = 16
    freq_value = c(11, 12, 13, 14, 15, 16, 18, 22),
    freq_count = c( 1,  1,  3,  3,  4,  2,  1,  1),
    country = 'USA',
    source     = "Ehresmann (1995), doi: 10.1093/infdis/171.3.679"
  ),
  d4  = list(median = 14, min = 12, max = 18, n =  8, country = 'USA',       source = "Bloch (1985)"),
  d5  = list(median = 12, min =  8, max = 17, n = 21, country = 'Australia', source = "Fielding (2005)"),
  d6  = list(median = 16, min = 11, max = 21, n = 30, country = 'Japan',     source = "Kobayashi (2020), doi: 10.1016/j.vaccine.2020.05.067"),
  d7  = list(median = 14, min = 11, max = 22, n = 16, country = 'USA',       source = "Ehresmann (1995), doi: 10.1093/infdis/171.3.679"),
  d8  = list(median = 14, min = 10, max = 21, n = 34, country = 'USA',       source = "Papania (1999), doi: 10.1542/peds.104.5.e59"),
  d9  = list(mean   = 13.8, sd = 2.7,         n = 22, country = 'Japan',     source = "Komabayashi (2018), doi: 10.7883/yoken.JJID.2018.083"),
  d10 = list(mean   = 14.2, sd = 2.9,         n = 38, country = 'Japan',     source = "Komabayashi (2018), doi: 10.7883/yoken.JJID.2018.083"),
  d11 = list(median = 14,   min = 13, max = 17, n =  9, country = 'USA',     source = "Sheline (1987)"),   # QA concern: see PHAC dataset notes
  d12 = list(
    freq_lower = c(12),
    freq_upper = c(15),
    freq_count = c(38),   # sum of the counts above
    country = 'Faroe Islands',
    source     = "Panum (1847), republished translation"
  ),

  d13 = list(  # Denver 2025, single-day exposure to rash onset
    freq_value = c(11, 12, 13, 16, 17, 18, 25),
    freq_count = c( 1,  1,  2,  2,  1,  1,  1),
    country = 'USA',
    source = "Metz (2026), doi: 10.15585/mmwr.mm7504a1"
  ),
  d14 = list(  # youth camp 23 to 30 December 2018. Every case has the camp week
               # as its exposure window, onsets 3 to 10 January 2019.
    freq_lower = c( 4,  5,  6,  7,  8,  9, 10, 11),
    freq_upper = c(11, 12, 13, 14, 15, 16, 17, 18),
    freq_count = c( 2,  2,  6,  2,  6,  4,  3,  3),
    country = 'Japan',
    source = "Kobayashi (2026), doi: 10.3389/fpubh.2026.1813637"
  ),
  d15 = list(  # passengers of one flight in February 2024, flight to first symptom
    freq_value = c( 7,  8, 10, 12, 14, 20),
    freq_count = c( 1,  2,  2,  2,  1,  1),
    country = 'Japan',
    source = "Tanaka (2025), doi: 10.1016/j.vaccine.2024.126652"
  ),
  # high school 1985, rash of the index case on 15 April to rash. Median read from Figure 1.
  d16 = list(median = 12, min = 9, max = 18, n = 69, country = 'USA',
             source = "Chen (1989), doi: 10.1093/oxfordjournals.aje.a115106")
)


# Mpox --------------------------------------------------------------------

# Underlying data based on mpox Systematic Review by Diaz Brochero et al (2025)
# published in BMJ Global Health: https://gh.bmj.com/content/10/1/e016906

datasets_Mpox <- list(            # Mpox
  d1  = list(median =  8, min =  2, max = 40, n =  78, country = 'Mixed',       subgroup = 'IIb', source = "Angelo (2023), doi: 10.1016/S1473-3099(22)00651-X"),
  d2  = list(median =  6, Q1  =  4, Q3  =  9, n =  77, country = 'Spain',       subgroup = 'IIb',source = "Catala (2022), doi: 10.1111/bjd.21790"),
  d3  = list(median =  7, Q1  =  4, Q3  = 10, n = 179, country = 'Germany',     subgroup = 'IIb',source = "Choudury (2022), doi: 10.3238/arztebl.m2022.0340"),
  d4  = list(median =  9, min =  4, max = 15, n =  30, country = 'Italy',       subgroup = 'IIb',source = "Gaspari (2022), doi: 10.1128/jcm.01365-22"),
  d5  = list(mean   = 8.2, sd = 4.7,          n = 209, country = 'Germany',     subgroup = 'IIb',source = "Kroger (2023), doi: 10.1007/s15010-023-01997-x"),
  d6  = list(median =  6, Q1  =  3, Q3  =  8, n =  86, country = 'France',      subgroup = 'IIb',source = "Mailhe (2023), doi: 10.1016/j.cmi.2022.08.012"),
  d7  = list(mean   = 8.1, sd = 4.4,          n =  13, country = 'Netherlands', subgroup = 'IIb',source = "Miura (2024), doi: 10.1093/infdis/jiad091"),
  d8  = list(median = 11, Q1  = 11, Q3  = 16, n =  16, country = 'Italy',       subgroup = 'IIb',source = "Moschese (2023), doi: 10.1016/j.jinf.2022.08.019"),
  d9  = list(median =  8, Q1  =  4, Q3  =  9, n =  18, country = 'Mexico',      subgroup = 'IIb',source = "Nunez (2023), doi: 10.1016/j.lana.2022.100392"),
  d10 = list(median =  7, Q1  =  5, Q3  = 11, n = 181, country = 'Spain',       subgroup = 'IIb',source = "Tarin-Vicente (2022), doi: 10.1016/S0140-6736(22)01436-2"),
  d11 = list(median =  7, Q1  =  4, Q3  = 11, n =  51, country = 'Mixed',       subgroup = 'IIb',source = "Thornhill (2022), doi: 10.1016/S0140-6736(22)02187-0"),
  d12 = list(median =  7, min =  3, max = 20, n =  23, country = 'Mixed',       subgroup = 'IIb',source = "Thornhill (2022a), doi: 10.1056/NEJMoa2207323"),
  d13 = list(
    freq_lower = c( 4, 0,     1, 2,   3, 0,    9, 0,   10, 1,  6, 0,    7, 0,    8,  1,  2,  1, 0,    1,  3, 0   ),
    freq_upper = c( 6,   8,  23, 5,   6,  14, 11,  24, 12, 6,  8,  18, 16,   2, 17, 29, 10,  6,  23,  3,  8,  12 ),
    freq_count = c( 1,   1,   1, 1,   1,   1,  1,   1,  1, 1,  1,   1,  1,   1,  1,  1,  1,  1,   1,  1,  1,   1 ),
    subgroup = 'IIb',
    country = 'USA',
    source     = "Charniga (2022), doi: 10.1101/2022.06.22.22276713"
  ),
  d14 = list(
    freq_value = c(  2,  3,  5,  7,  8,  9, 10, 11, 17 ),
    freq_count = c(  2,  1,  4,  2,  2,  2,  4,  1,  1 ),
    subgroup = 'IIb',
    country = 'Spain',
    source     = "Cobos (2023), doi: 10.37201/req/112.2022"
  ),
  d15 = list(
    # 30 cases as in the paper and its public data, 15 with an exact exposure date
    freq_lower = c( 0,  0,  0,  0,  1,  1,  2,  2,  3,  3,  4,  5,  6,  6,  6,
                    7,  7,  8,  9, 10, 11, 12, 15, 19, 19 ),
    freq_upper = c( 2,  3,  7, 12,  4, 15,  2,  9,  3,  8,  4,  5,  6, 12, 13,
                    7, 14, 13,  9, 10, 11, 22, 22, 19, 24 ),
    freq_count = c( 1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  2,  1,  1,
                    2,  1,  1,  2,  1,  3,  1,  1,  1,  1 ),
    subgroup = 'IIb',
    country = 'Italy',
    source     = "Guzzetta (2022), doi: 10.3201/eid2810.221126"
  ),
  d16 = list(
    freq_lower = c( 0,   0,   0,     1,   1,   1,   2,   2,   2,   2,   2,   3,   3,
                    3,   4,   4,   5,   5,   5,   6,   6,   6,   6,   7,   7,   7,
                    7,   8,   8,   8,   9,   9,   9,   9,  10,  10,  10,  11,  11,  
                    12,  12,  13,  13,  14,  14,  15,  15,  15,  15,  16,  16,  17,  
                    18,  18,  18,  19,  19,  20,  20,  21,  21,  22,  30 ),
    freq_upper = c(   2,   3,   4,   1,   3,   6,   2,   3,   4,   6,   7,   3,   4,   
                      7,   4,   7,   5,   6,   8,   6,   7,  10,  11,   7,  10,  11,  
                      12,   8,   9,  13,   9,  10,  12,  14,  10,  11,  13,  11,  12,  
                      12,  15,  13,  15,  14,  19,  15,  16,  19,  20,  17,  20,  17,  
                      18,  19,  23,  19,  20,  21,  24,  23,  25,  26,  35 ),
    freq_count = c(   1,   1,   2,   1,   1,   1,   1,   1,   2,   1,   1,   2,   2,   
                      3,   7,   1,   6,   1,   1,   5,   2,   1,   1,   6,   1,   1,   
                      1,   4,   1,   4,   5,   1,   1,   1,   8,   2,   1,   4,   2,   
                      2,   3,   1,   1,   2,   2,   2,   1,   1,   4,   1,   1,   1,   
                      1,   1,   1,   1,   1,   1,   1,   1,   1,   1,   1 ),
    subgroup = 'IIb',
    country = 'Mixed',
    source     = "McFarland (2023), doi: 10.2807/1560-7917.ES.2023.28.27.2200806"
  ),

  d17 = list(median = 8.5, Q1 = 5.0, Q3 = 11.8, n = 34, country = 'China', subgroup = 'IIb', source = "Zong (2023), doi: 10.1016/j.bsheal.2023.10.003"),
  d18 = list(median = 9,   Q1 = 7,   Q3 = 13,   n = 19, country = 'China', subgroup = 'IIb', source = "Dou (2023), doi: 10.1080/22221751.2023.2254407"),

  d19 = list(  # 18 cases confirmed by 31 May 2022, a different set from d7
    freq_lower = c( 0,  1,  5,  5,  6,  6,  7,  8,  9, 12, 14, 15, 19),
    freq_upper = c( 6,  8,  5, 15,  6, 16,  7,  8,  9, 12, 14, 19, 19),
    freq_count = c( 1,  1,  1,  1,  4,  1,  1,  3,  1,  1,  1,  1,  1),
    subgroup = 'IIb',
    country = 'Netherlands',
    source     = "Miura (2022), doi: 10.2807/1560-7917.ES.2022.27.24.2200448"
  ),
  d20 = list(  # piercing or tattoo at one parlour to lymphadenopathy. Values from the
               # supplement through the Ponce (2024) repository, they give the printed median 7 and IQR 6 to 9.
    freq_value = c( 3,  5,  6,  7,  8,  9, 10, 13, 18),
    freq_count = c( 1,  2,  2,  6,  3,  4,  1,  1,  1),
    subgroup = 'IIb',
    country = 'Spain',
    source     = "Viedma-Martinez (2023), doi: 10.1056/NEJMc2210823"
  ),
  d21 = list(  # Indiana 2003, exposure and onset dates of Table 2. Case 9, negative on
               # every test, is left out.
    freq_lower = c( 8,  3,  4,  1, 10, 14),
    freq_upper = c( 8,  8,  9, 11, 15, 14),
    freq_count = c( 1,  1,  1,  3,  1,  1),
    subgroup = 'IIa',
    country = 'USA',
    source     = "Kile (2005), doi: 10.1001/archpedi.159.11.1022"
  ),
  d22 = list(  # Wisconsin 2003. Four dated exposures, seven bounded above only.
    freq_lower = c( 3,  5,  9, 11,  0,  0,  0,  0,  0,  0,  0),
    freq_upper = c( 3,  5,  9, 11,  4, 10, 13, 15, 20, 22, 24),
    freq_count = rep(1, 11),
    subgroup = 'IIa',
    country = 'USA',
    source     = "Reed (2004), doi: 10.1056/NEJMoa032299"
  ),
  d23 = list(  # tecovirimat patients, May to August 2022, Table 2. Exposure
               # to first symptoms known for 230 of 549.
    median = 7, Q1 = 4, Q3 = 9, n = 230,
    subgroup = 'IIb',
    country = 'USA',
    source     = "O'Laughlin (2022), doi: 10.15585/mmwr.mm7137e1"
  )
)


# Cholera -----------------------------------------------------------------

# Underlying data based on Cholera Systematic Review by Azman et al (2013)
# published in Journal of Infection: https://www.journalofinfection.com/article/S0163-4453(12)00347-7/fulltext

datasets_Cholera <- list(         # Cholera
  d1  = list(median =  21/24, min =  19/24, max = 49/24, n =  7,  country = 'USA', subgroup = "O139", source = "Morris (1995), doi: 10.1093/infdis/171.4.903"),
  d2  = list(median =  31/24, min =  19/24, max = 64/24, n =  11, country = 'USA', subgroup = "O139", source = "Morris (1995), doi: 10.1093/infdis/171.4.903"),
  d3  = list(
    freq_lower = c( 0,   1.0, 1.5, 2.0, 2.0, 1.0, 2.0, 3.0, 6.0, 7.0 ),
    freq_upper = c( 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 8.0,11.0 ),
    freq_count = c(   6,   9,   2,   1,   2,   1,   1,   1,   1,   1 ),
    subgroup = "O1 Classical",
    country = "United Kingdom",
    source = "Snow (1855), 'On the Mode of Communication of Cholera', 2nd ed."
  ),
  d4  = list(
    # Histogram bins read in hours, converted to days (/24)
    # Bin at x = onset between x and x+10 hours
    freq_lower = c( 20,  30,  40,  50,  60,  70,  80,  90, 100, 110, 120, 150 ) / 24,  # days: 0.833, 1.25, 1.667, 2.083, 2.5, 2.917, 3.333, 3.75, 4.167, 4.583, 5.0, 6.25
    freq_upper = c( 30,  40,  50,  60,  70,  80,  90, 100, 110, 120, 130, 160 ) / 24,  # days: 1.25, 1.667, 2.083, 2.5, 2.917, 3.333, 3.75, 4.167, 4.583, 5.0, 5.417, 6.667
    freq_count = c(  3,   5,   5,   7,   4,   4,   3,   3,   2,   2,   1,   1 ),
    subgroup = "O1 Classical",
    country = 'USA',
    source = "Cash (1974), doi: 10.1093/infdis/129.1.45"
  ),
  d5  = list(
    # Histogram bins read in hours, converted to days (/24)
    # Bin at x = onset between x and x+10 hours
    freq_lower = c( 10,  20,  30,  40,  50,  60,  70,  80 ) / 24,  # days: 0.417, 0.833, 1.25, 1.667, 2.083, 2.5, 2.917, 3.333
    freq_upper = c( 20,  30,  40,  50,  60,  70,  80,  90 ) / 24,  # days: 0.833, 1.25, 1.667, 2.083, 2.5, 2.917, 3.333, 3.75
    freq_count = c(  3,   5,   1,   2,   7,   2,   1,   1 ),
    subgroup = "O1 Classical",
    country = 'USA',
    source = "Cash (1974), doi: 10.1093/infdis/129.1.45"
  ),
  d6  = list(
    freq_lower = c( 0,    1,  2,  3,  4,  5,  6 ),
    freq_upper = c(   1,  2,  3,  4,  5,  6,  7 ),
    freq_count = c(   6, 26, 23,  6,  3,  1,  1 ),
    subgroup = 'O1 El Tor',
    source = "Eberhart-Phillips (1996), doi: 10.1017/S0950268800058891"
  ),
  d7  = list(
    # Exact incubation period values in hours, converted to days (/24)
    # The observation of 203 hours could be excluded, as that refers to a rectal swap of an asymptomatic patient.
    # This is kept in for now for consistency with the literature.
    freq_value = c(  4,  24,  31,  34,  36,  38,  44,  57,  59,  61,  62, 114, 133, 203 ) / 24,
    freq_count = c(  1,   1,   1,   3,   2,   2,   1,   1,   1,   1,   1,   1,   1,   1 ),
    subgroup = "O1 El Tor Ogawa",
    country = 'Singapore',
    source = "Goh (1984), doi: 10.1093/ije/13.2.210"
  ),
  d8  = list(
    # Vaccinees who developed clinical cholera, ranges in hours converted to days (/24)
    # Table IV: Inaba 569B, 10^6 CFU — vaccinees (3/6 attacked): range 75-97 hrs
    # Table V:  Ogawa 395, 10^6 CFU  — vaccinees (6/8 attacked): range 15-110 hrs
    freq_lower = c( 75,  15 ) / 24,
    freq_upper = c( 97, 110 ) / 24,
    freq_count = c(  3,   6 ),
    subgroup = "O1 Classical",
    country = 'USA',
    source = "Levine (1979), doi: 10.1016/0035-9203(79)90119-6"
  ),
  d9  = list(
    # Unimmunized controls who developed clinical cholera, ranges in hours converted to days (/24)
    # Table IV: Inaba 569B, 10^6 CFU — controls (3/6 attacked): range 25-70 hrs
    # Table V:  Ogawa 395, 10^6 CFU  — controls (8/8 attacked): range 15-104 hrs
    freq_lower = c( 25,  15 ) / 24,
    freq_upper = c( 70, 104 ) / 24,
    freq_count = c(  3,   8 ),
    country = 'USA',
    subgroup = "O1 Classical",
    source = "Levine (1979), doi: 10.1016/0035-9203(79)90119-6"  
  ),
  d10 = list(
    # Exact dot plot values in hours, converted to days (/24)
    # All four gastric condition groups combined (circles, triangles, squares)
    # Gastrectomized: 0(x4), 2(x2), 5, 12(x2), 15, 22(x2), 24(x2), 48(x6), 72
    # Achlorhydric:   12(x2), 22(x4), 48(x2), 72, 96
    # Normochlorhydric: 22, 48, 72(x3), 96(x2), 144(x3)
    # Not examined:   22(x2), 48(x4), 72(x2), 96, 120
    freq_value = c( 0,    2,  5, 12, 15, 22, 24, 48, 72, 96, 120, 144 ) / 24,
    freq_count = c(   4,  2,  1,  4,  1, 11,  2, 13,   7,  4,   1,   3 ),
    country = 'Italy',
    subgroup = "O1 El Tor Ogawa",
    source = "Schiraldi (1974), PMCID: PMC2366304"
  ),
  d11 = list(
    freq_lower = c(0,   24, 49, 72)/24,
    freq_upper = c(24, 48, 72, 150)/24,
    freq_count = c(1, 15, 5, 2),
    subgroup = "O1 El Tor",
    country = 'USA',
    source = "Sutton (1974), doi: 10.1017/S0022172400023688"
  ),
  d12 = list(
    # Table 1: time to onset of diarrhea, ranges in hours converted to days
    # 10^5 CFU arm: 8 cases, range 25-57h
    # 10^6 CFU arm: 14 cases, range 21.5-54.5h
    freq_lower = c( 25.0,  21.5 ) / 24,
    freq_upper = c( 57.0,  54.5 ) / 24,
    freq_count = c(     8,    14 ),
    subgroup = "O139",
    country = "USA",
    source = "Cohen (1999), doi: 10.1128/IAI.67.12.6346-6349.1999"
  ),
  d13 = list(
    # Table 4: challenge study, controls challenged with 5x10^6 cfu MO10
    # Individual incubation periods in hours, converted to days
    # Controls C, I, N, O, P had diarrhoea; E had 0 stool output (excluded)
    freq_value = c( 21, 45, 21, 22, 20 ) / 24,
    freq_count = c(  1,  1,  1,  1,  1 ),
    subgroup = "O139",
    country = "USA",
    source = "Coster (1995), doi: 10.1016/S0140-6736(95)90698-3"
  ),
  d15 = list(
    mean  = 28.4 / 24,    # 1.183 days
    sd    =  8.7 / 24,    # 0.363 days
    n        = 34,
    subgroup = "O1 El Tor",
    country  = "USA",
    source   = "Sack (1998), doi: 10.1128/iai.66.5.1968-1972.1998"
  ),
  d16 = list(
    # Taylor et al. (1993), J Infect Dis 167(6):1330-1335
    # Cholera outbreak associated with imported frozen coconut milk, Maryland, USA
    # Party A on 17 August 1991; 3 symptomatic cases among 6 attendees
    freq_lower = c( 14,  7, 24) / 24,   # days
    freq_upper = c( 14,  7, 72) / 24,   # days; attendees 1 & 2 are point estimates (lower == upper)
    freq_count = c(  1,  1,  1),
    subgroup   = "O1 El Tor Ogawa",
    country    = "USA",
    source     = "Taylor (1993), doi: 10.1093/infdis/167.6.1330"
  )
)


# RVF ---------------------------------------------------------------------

# Underlying data based on VBD Systematic Review by Rudolph et al (2014)
# published in AJTMH: https://doi.org/10.4269/ajtmh.13-0403

datasets_RVF <- list(
    # 6 cases: males aged 32-64, South Africa (Johannesburg), contact with infected animal tissue during 1950-51 SA epizootic
    # Mundel B, Gear J. S Afr Med J. 1951;25:797-800. PMID:1488672
    # 1 case: adult male, USA, laboratory infection while grinding mouse brain tissue
    # Became ill 6 days after accidental aerosol/skin contamination
    # Sabin AB, Blumberg RW. Proc Soc Exp Biol Med. 1947;64:385-389. doi:10.3181/00379727-64-15803
    # Note: incubation of 6 days confirmed in secondary literature (PMC10316118)
    # 6 cases: NAMRU-3 staff, Egypt, November 1977
    # All 6 developed virologically confirmed RVF 3 days after
    # inhaling virus aerosol during sheep slaughter (single shared exposure)
    # Hoogstraal H et al. Trans R Soc Trop Med Hyg. 1979;73(6):624-629.
    # doi:10.1016/0035-9203(79)90005-1  PMID:44038
  d1 = list(
    freq_value = c(3,4,6),
    freq_count = c(6,6,1),
    country = 'Mixed',
    source = "Hoogstraal (1979), Sabin (1947), and Mundel & Gear (1951)"
  ),
  d2 = list(
    # Veterinary school cluster, South Africa 2008 RVF outbreak
    # Exposure date known (animal autopsy); mean = 4.3 days, range 4-5 days
    # Median estimated via inverse Wan et al. (2014) Scenario S1 formula:
    # m = [4n*xbar - (n+1)(a+b)] / [2(n-1)]; result ~4.0 days across n=5-7
    # min and max taken directly from paper
    median = 4.0, min    = 4, max    = 5, n      = 6,   # approximate; veterinary school subgroup of 8 confirmed cases
    country = 'South Africa',
    source = "Archer (2011), doi:10.7196/samj.4544"
  ),
  d3 = list(  # three laboratory workers in England, 1931, from a necropsy on
              # infected lambs to the first symptoms
    freq_value = c(5.5, 6),
    freq_count = c(1, 2),
    country = 'United Kingdom',
    source = "Findlay (1932), doi: 10.1016/S0035-9203(32)90042-X"
  )
)

# CCHF --------------------------------------------------------------------

# PubMed search: (CCHF OR "Crimean-Congo hemorrhagic fever" ) AND "incubation period" 

datasets_CCHF <- list( 
  d1 = list( mean   = 4.00, sd     = 2.40, n      = 49, source = "Arslan (2024), doi: 10.14744/nci.2023.09815" ), # Tick-bite patients only (55.7% of 88 total). Range 1-11d.
  d2 = list(           #N=12 Iranian HCW, blood/nosocomial exposure only.
    freq_value  = c(22, 2, 2, 7, 7, 5, 13, 6, 4, 1, 5, 8),
    freq_count  = c( 1, 1, 1, 1, 1, 1,  1, 1, 1, 1, 1, 1),
    country     = 'Iran',
    source      = "Fazlalipour (2024), doi:10.1186/s12879-024-10199"
  ),
  d3 = list(           #Table 2 footnotes. Nosocomial cases: Case A intact skin/blood IP<20h (encoded as 1d, anomalous per authors), Case B conjunctival splash IP=5d, Case C needlestick IP=8d.
    freq_value = c(1, 5, 8),
    freq_count = c(1, 1, 1),
    country    = 'Iran',
    source = "Naderi (2013), doi:10.4269/ajtmh.2012.12-0337"
  ),
  d4 = list( median = 3, Q1 = 2, Q3 = 4, n = 64, country = 'Turkey', source = "Be\u015ftepe Dursun (2021), doi: 10.1002/jca.21875"),
  d5 = list( mean   = 5.5, sd     = 3.60, n      = 64, country = 'Turkey', source = "Koksal (2010), doi: 10.1016/j.jcv.2009.11.007" ), 
  d6 = list( mean   = 4.9, sd     = 3.90, n      = 72, country = 'Turkey', source = "Koksal (2010), doi: 10.1016/j.jcv.2009.11.007" )
)

datasets_CCHF_extended <- list(  # this includes approximations
  d1 = list( mean   = 4.00, sd     = 2.40, n      = 49, 
              source = "Arslan (2024), doi:10.14744/nci.2023.09815",
              country = 'Turkey',
              subgroup = "tick-bite" ), # Tick-bite patients only (55.7% of 88 total). Range 1-11d.
  d2 = list(           #N=12 Iranian HCW, blood/nosocomial exposure only.
    freq_value  = c(22, 2, 2, 7, 7, 5, 13, 6, 4, 1, 5, 8),
    freq_count  = c( 1, 1, 1, 1, 1, 1,  1, 1, 1, 1, 1, 1),
    source      = "Fazlalipour (2024), doi:10.1186/s12879-024-10199",
    country     = 'Iran',
    subgroup    = "nosocomial"
  ),
  d4 = list(           #Table 2 footnotes. Nosocomial cases: Case A intact skin/blood IP<20h (encoded as 1d, anomalous per authors), Case B conjunctival splash IP=5d, Case C needlestick IP=8d.
    freq_value = c(1, 5, 8),
    freq_count = c(1, 1, 1),
    country    = 'Iran',
    source = "Naderi (2013), doi:10.4269/ajtmh.2012.12-0337",
    subgroup = "nosocomial"
  ),
  d5 = list( median = 3, Q1 = 2, Q3 = 4, n = 64, 
              source = "Be\u015ftepe Dursun (2021), doi: 10.1002/jca.21875",
              country = 'Turkey',
              subgroup = "other"),  # mix of patients in hospital
  d6 = list( mean   = 5.5, sd     = 3.60, n      = 64, 
              country = 'Turkey',
              source = "Koksal (2010), doi: 10.1016/j.jcv.2009.11.007",
              subgroup = "other"),  # mix of patients in hospital, ribavirin + supportive care
  d7 = list( mean   = 4.9, sd     = 3.90, n      = 72, 
              country = 'Turkey',
              source = "Koksal (2010), doi: 10.1016/j.jcv.2009.11.007",
              subgroup = "other"),  # mix of patients in hospital, supportive care only
  # --- Swanepoel et al. 1989 (Rev Infect Dis 11 Suppl 4:S794-S800, PMID 2749111)
  # 50 cases, South Africa 1981-1987 (superset of 1987 paper)
  cchf_swanepoel_1989_tick = list(
    median = 2.5,   # Wan est. = 2.3, rounded up; mean 3.4, right-skewed [Median estimated from mean (3.4d) via Wan et al. (2014) BMC Med Res Methodol 14:135.]
    min    = 2.0,
    max    = 7.0,
    n      = 17,
    country = 'South Africa',
    source = "Swanepoel (1989), doi:10.1093/clinids/11.Supplement_4.S794",
    subgroup = "tick-bite"
  ),
  cchf_swanepoel_1989_livestock = list(
    median = 4.0,   # Wan est. = 3.9
    min    = 2.0,
    max    = 9.0,
    n      = 14,
    country = 'South Africa',
    source = "Swanepoel (1989), doi:10.1093/clinids/11.Supplement_4.S794",
    subgroup = "other"  # livestock
  ),
  cchf_swanepoel_1989_nosocomial = list(
    median = 6.0,   # Wan est. = 6.2, rounded to 6.0
    min    = 3.0,
    max    = 7.0,
    n      = 5,
    country = 'South Africa',
    source = "Swanepoel (1989), doi:10.1093/clinids/11.Supplement_4.S794",
    subgroup = "nosocomial"
  ),
  cchf_pshenichnaya_2016 = list( # Table 1 and case narratives. N=3 secondary cases via possible sexual contact, Russia. IPs interval-censored from exposure window. Transmission route unconfirmed — extended dataset only.
    freq_lower = c(3, 2, 8),
    freq_upper = c(5, 3, 9),
    freq_count = c(1, 1, 1),
    country = 'Russia',
    source = "Pshenichnaya (2016), doi:10.1016/j.ijid.2016.02.1008",
    subgroup = "sexual-transmission"
  ),

  d8 = list(  # Mauritania 2003, date of infection to clinical onset
    freq_value = c( 4,  5,  7,  8,  9, 10, 11, 21, 22),
    freq_count = c( 2,  6,  5,  1,  1,  1,  1,  1,  1),
    country = 'Mauritania',
    source = "Nabeth (2004), doi: 10.3201/eid1012.040535",
    subgroup = "other"
  ),
  d9  = list( mean = 3.7, sd = 1.5, n = 45,   # 45 of 60 patients with tick contact, range 1 to 10
              country = 'Turkey',
              source = "Aksoy (2016), doi: 10.1159/000442177",
              subgroup = "tick-bite" ),
  d10 = list( median = 4, min = 0, max = 26, n = 14,   # 14 of 18 patients with a tick bite
              country = 'Turkey',
              source = "Yagci-Caglayik (2020), doi: 10.2807/1560-7917.ES.2020.25.10.1900284",
              subgroup = "tick-bite" ),
  d11 = list( mean = 3.8, sd = 2.7, n = 23,   # n is the number with a tick bite, not stated for the statistic
              country = 'Turkey',
              source = "Gozdas (2019), doi: 10.4314/ahs.v19i1.16",
              subgroup = "tick-bite" ),

  d12 = list(  # health care workers, dated procedure to symptoms. 3 of 7 have a stated delay.
    freq_value = c(2),
    freq_count = c(3),
    country = 'Turkey',
    source = "Celikbas (2014), doi: 10.3201/eid2003.131353",
    subgroup = "nosocomial"
  ),
  d13 = list(  # Table 1, days of contact with the index case to onset. Two visitors
               # with two contact days each and two staff with one.
    freq_lower = c(7, 5, 5, 6),
    freq_upper = c(9, 6, 5, 6),
    freq_count = c(1, 1, 1, 1),
    country = 'Turkey',
    source = "Yildirmak (2016), doi: 10.1007/s15010-016-0923-x",
    subgroup = "nosocomial"
  )
)


# COVID-19 ----------------------------------------------------------------

# Underlying data based on COVID-19 Systematic Review by Xu et al (2023)
# published in BMC Medicine: https://link.springer.com/article/10.1186/s12916-023-03070-8

datasets_COVID_19 <- list(
  
  # --- Wildtype ---
  d1  = list( median = 7,    min = 4,    max = 12,    n = 8,    source = "Shen (2020), doi: 10.1093/ofid/ofaa231",                        country = "China",       subgroup = "Wildtype" ),
  d2  = list( median = 4.3,  Q1 = 2.5,  Q3 = 6.5,    n = 53,   source = "Bender (2021), doi: 10.3201/eid2704.204576",                     country = "Germany",     subgroup = "Wildtype" ),
  d3  = list( median = 6,    min = 1,    max = 13,    n = 27,   source = "Liu (2020), doi: 10.1097/JCMA.0000000000000411",                country = "China",       subgroup = "Wildtype" ),
  d4  = list( mean = 8.23,   sd = 3.58,              n = 22,   source = "Song (2020), doi: 10.1016/j.jinf.2020.04.018",                   country = "China",       subgroup = "Wildtype" ),
  d5  = list( median = 3,    min = 0,    max = 15,    n = 10,   source = "Ki (2020), doi: 10.4178/epih.e2020007",                         country = "South Korea", subgroup = "Wildtype" ),  # min encoded as 0: integer-day same-day onset recorded as 0
  d6  = list( median = 8.5,  min = 1,    max = 24,    n = 28,   source = "Mao (2020), doi: 10.1186/s12889-020-09606-4",                   country = "China",       subgroup = "Wildtype" ),
  # In d7 to d9 the limits are interquartile ranges (abstract and results table)
  d7  = list( median = 7,    Q1  = 2,    Q3  = 12,    n = 8,    source = "Zhang (2020), doi: 10.1186/s12879-020-05570-x",                 country = "China",       subgroup = "Wildtype" ),
  d8  = list( median = 8,    Q1  = 4,    Q3  = 13,    n = 23,   source = "Zhang (2020), doi: 10.1186/s12879-020-05570-x",                 country = "China",       subgroup = "Wildtype" ),
  d9  = list( median = 10,   Q1  = 7,    Q3  = 15,    n = 46,   source = "Zhang (2020), doi: 10.1186/s12879-020-05570-x",                 country = "China",       subgroup = "Wildtype" ),
  d10 = list( median = 9,    min = 0,    max = 20,    n = 85,   source = "Guo (2020), doi: 10.1186/s12916-020-01719-2",                   country = "China",       subgroup = "Wildtype" ),
  d11 = list( median = 5,    Q1  = 2,    Q3  = 8,     n = 2907, source = "Nie (2020), doi: 10.1093/infdis/jiaa211",                       country = "China",       subgroup = "Wildtype" ),
  d12 = list( median = 8.5,  min = 6,    max = 12,    n = 75,   source = "Du (2021), doi: 10.7883/yoken.JJID.2021.274",                   country = "China",       subgroup = "Wildtype" ),
  d13 = list( mean = 9.1,    sd = 3.7,               n = 43,   source = "Hua (2020), doi: 10.1002/jmv.26180",                             country = "China",       subgroup = "Wildtype" ),
  d14 = list( median = 5,    min = 1,    max = 11,    n = 15,   source = "Wong (2020), doi: 10.4269/ajtmh.20-0771",                       country = "Brunei",      subgroup = "Wildtype" ),
  d15 = list( median = 5.7,  Q1 = 3.2,  Q3 = 8.8,    n = 268,  source = "Hu (2021), doi: 10.1038/s41467-021-21710-6",                     country = "China",       subgroup = "Wildtype" ),
  d16 = list( mean = 6.8,    sd = 4.1,               n = 254,  source = "Zhao (2021a), doi: 10.1016/j.epidem.2021.100482",                country = "China",       subgroup = "Wildtype" ),
  
  d17 = list(
    # n=256, Bavaria Germany, Wildtype. Jan 20 – Mar 19 2020.
    # Interval-censored: lower = onset - right_expo, upper = onset - left_expo.
    # 67 cases where left_expo = right_expo (point exposure): lower set to 0.
    # 10 cases with upper > 20 days reflect wide exposure windows (uninformative but valid).
    # Replaces summary-statistic entry d17 (mean=4.6, sd=3.0, n=256).
    freq_lower = c(
      6, 3, 4, 6, 1, 2, 2, 2, 0, 3, 9, 0, 2, 0, 0, 2, 3, 4, 1, 1,
      1, 2, 1, 5, 0, 1, 7, 0, 0, 7, 0, 6, 1, 3, 2, 5, 0, 1, 2, 2,
      4, 0, 0, 12, 1, 0, 11, 9, 5, 3, 3, 7, 7, 7, 6, 6, 0, 1, 1, 1,
      3, 1, 1, 9, 2, 0, 0, 4, 2, 2, 4, 4, 1, 5, 3, 8, 15, 2, 2, 3,
      15, 3, 1, 2, 4, 4, 7, 0, 0, 3, 6, 1, 0, 0, 2, 1, 1, 1, 3, 3,
      0, 1, 3, 9, 2, 0, 2, 0, 7, 9, 5, 4, 0, 0, 0, 0, 3, 3, 1, 1,
      11, 2, 0, 2, 2, 1, 5, 6, 9, 0, 5, 0, 2, 1, 2, 7, 1, 1, 7, 0,
      5, 3, 1, 4, 0, 1, 3, 2, 1, 0, 0, 4, 1, 10, 0, 2, 2, 0, 5, 10,
      0, 1, 2, 2, 0, 0, 7, 1, 1, 0, 0, 0, 0, 0, 3, 6, 0, 0, 0, 0,
      2, 1, 2, 2, 1, 3, 0, 2, 1, 1, 1, 0, 2, 2, 2, 0, 1, 0, 3, 2,
      2, 0, 2, 2, 8, 1, 0, 1, 1, 4, 5, 1, 8, 15, 2, 0, 3, 2, 0, 4,
      2, 0, 0, 2, 0, 5, 1, 6, 0, 2, 1, 0, 1, 0, 0, 0, 2, 1, 2, 2,
      2, 2, 0, 1, 2, 7, 0, 0, 3, 0, 9, 9, 1, 6, 5, 2
    ),
    freq_upper = c(
      13, 6, 6, 10, 3, 4, 6, 43, 7, 10, 12, 3, 6, 2, 3, 5, 5, 7, 3, 8,
      4, 5, 4, 12, 5, 2, 13, 6, 7, 9, 2, 13, 8, 10, 7, 6, 3, 6, 8, 9,
      6, 26, 7, 12, 3, 11, 16, 15, 25, 6, 9, 11, 11, 9, 7, 10, 7, 5, 7, 3,
      9, 8, 3, 16, 6, 3, 8, 11, 5, 6, 4, 6, 8, 9, 10, 12, 17, 8, 9, 9,
      20, 6, 4, 8, 7, 8, 13, 6, 1, 9, 13, 3, 6, 7, 3, 3, 2, 23, 6, 10,
      5, 3, 7, 16, 6, 5, 3, 4, 8, 14, 10, 12, 7, 21, 3, 5, 9, 7, 6, 5,
      15, 8, 4, 9, 5, 8, 7, 9, 14, 4, 12, 4, 5, 5, 5, 8, 9, 6, 14, 7,
      5, 7, 3, 5, 5, 7, 8, 9, 5, 8, 6, 7, 9, 13, 2, 5, 6, 3, 6, 12,
      3, 4, 4, 9, 2, 5, 14, 4, 4, 5, 3, 5, 3, 6, 7, 8, 6, 4, 4, 5,
      5, 12, 5, 9, 5, 8, 6, 3, 6, 5, 3, 15, 4, 6, 22, 12, 4, 4, 32, 5,
      6, 36, 9, 5, 12, 4, 41, 3, 3, 7, 13, 4, 13, 17, 6, 4, 8, 5, 3, 11,
      6, 8, 7, 5, 2, 9, 5, 10, 3, 6, 3, 6, 7, 6, 4, 41, 4, 4, 4, 6,
      10, 7, 4, 5, 6, 7, 4, 5, 7, 19, 10, 13, 3, 8, 7, 4
    ),
    freq_count = c(rep(1, 256)),
    source  = "B\u00f6hm (2021), doi: 10.1017/S0950268821000510",
    country = "Germany",
    subgroup = "Wildtype"
  ),
  
  # d18 removed: superseded by d_bohmer_2020 below (same study, interval-censored individual data)
  d19 = list( median = 5.4,  min = 1,    max = 21,    n = 178,  source = "Yang (2020), doi: 10.1017/S0950268820001338",                   country = "China",       subgroup = "Wildtype" ),
  d21 = list( median = 5.5,  min = 3,    max = 12,    n = 8,    source = "Han (2020), doi: 10.4178/epih.e2020056",                        country = "South Korea", subgroup = "Wildtype" ),
  
  d22 = list(
    # Fig 1, Kong (2020). Exact integer incubation periods, n=136.
    # All three age groups (0-14, 15-64, ≥65) combined.
    # Point observations: lower = upper = value; 0.1 floor not needed (min = 1).
    # Replaces summary-statistic entry d22 (median=8.3, Q1=4.9, Q3=12, n=136).
    freq_value = c(1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17),
    freq_count = c(2,  8,  6, 11,  8, 12, 13,  8, 11, 13,  7, 10,  9,  3,  5,  5,  5),
    source  = "Kong (2020), doi: 10.1002/agm2.12114",
    country = "China",
    subgroup = "Wildtype"
  ),
  
  d23 = list(
    # Fig 1 histogram, Xiao (2021). Shenzhen (n=176) + Hefei (n=41) combined, n=217.
    # Digitised from histogram; n=217 and mean=8.59 verified against reported 8.58.
    freq_value = c( 1,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 18),
    freq_count = c( 4, 15, 19, 16, 26, 20, 15, 12, 21, 17, 13,  9,  8,  6, 12,  2,  2),
    source  = "Xiao (2021), doi: 10.1186/s12199-021-00935-3",
    country = "China",
    subgroup = "Wildtype"
  ),
  
  d24 = list( mean = 5.83,   sd = 3.73,              n = 180,  source = "Dai (2020), doi: 10.2147/RMHP.S257907",                          country = "China",       subgroup = "Wildtype" ),
  d25 = list( median = 2,    min = 1,    max = 4,     n = 6,    source = "Huang (2020), doi: 10.1016/j.jinf.2020.03.006",                 country = "China",       subgroup = "Wildtype" ),
  d26 = list( mean = 6.5,    sd = 4.58,              n = 102,  source = "Zhao (2021b), doi: 10.1097/MD.0000000000027846",                 country = "China",       subgroup = "Wildtype" ),
  d27 = list( mean = 8.67,   sd = 5.16,              n = 957,  source = "Li (2020), doi: 10.3389/fpubh.2020.577431",                      country = "China",       subgroup = "Wildtype" ),
  d28 = list( median = 4,    min = 0,    max = 11,    n = 45,   source = "Bernal Lopez (2022), doi: 10.2807/1560-7917.ES.2022.27.15.2001551",   country = "UK",          subgroup = "Wildtype" ),  # min encoded as 0: integer-day same-day onset recorded as 0
  d29 = list( median = 4,    min = 2,    max = 11,    n = 12,   source = "Bernal Lopez (2022), doi: 10.2807/1560-7917.ES.2022.27.15.2001551",   country = "UK",          subgroup = "Wildtype" ),
  
  # --- Omicron ---
  d30 = list( mean = 4.58,   sd = 1.72,              n = 57,   source = "Mefsin (2022), doi: 10.3201/eid2809.220613",                     country = "China",       subgroup = "Omicron" ),
  d31 = list( mean = 4.42,   sd = 1.42,              n = 23,   source = "Mefsin (2022), doi: 10.3201/eid2809.220613",                     country = "China",       subgroup = "Omicron" ),
  d32 = list( median = 3,    min = 0,    max = 8,     n = 81,   source = "Brandal (2021), doi: 10.2807/1560-7917.ES.2021.26.50.2101147",  country = "Norway",      subgroup = "Omicron" ),  # min encoded as 0: integer-day same-day onset recorded as 0
  d34 = list( mean = 3.2,    sd = 2.2,               n = 258,  source = "Backer (2022), doi: 10.2807/1560-7917.ES.2022.27.6.2200042",     country = "Netherlands", subgroup = "Omicron" ),
  
  d36 = list(
    # Fig 2. Contact tracing, Japan, Jan 2022. L452R-confirmed Omicron BA.1, n=77.
    # Single known exposure date -> point observations, no interval censoring.
    # Digitised from density histogram; n=77 and mean=3.04 verified against reported 3.03.
    # Supersedes summary entry d36 (mean=3.03, sd=1.33, n=77).
    freq_value = c(1,  2,  3,  4, 5, 6, 7),
    freq_count = c(7, 21, 28, 10, 6, 4, 1),
    source   = "Tanaka (2022), doi: 10.3390/ijerph19106330",
    country  = "Japan",
    subgroup = "Omicron"
  ),
  
  d39 = list( mean = 3.5,    sd = 1.4,               n = 22,   source = "Liu (2022), doi: 10.1016/j.onehlt.2022.100425",                  country = "South Korea", subgroup = "Omicron" ),
  d43 = list( median = 3,    Q1 = 2,    Q3 = 4,      n = 36,   source = "Zeng (2023), doi: 10.3201/eid2904.220854",                       country = "Singapore",   subgroup = "Omicron" ),
  d44 = list( mean = 3.27,   sd = 1.05,              n = 500,  source = "Xiong (2023), doi: 10.3201/eid2902.221243",                      country = "China",       subgroup = "Omicron" ),
  d45 = list( mean = 4.6,    sd = 2.1,               n = 52,   source = "Wei (2023), doi: 10.1111/irv.13097",                             country = "China",       subgroup = "Omicron" ),
  
  # --- Delta ---
  d33 = list( mean = 4.4,    sd = 2.5,               n = 255,  source = "Backer (2022), doi: 10.2807/1560-7917.ES.2022.27.6.2200042",     country = "Netherlands", subgroup = "Delta" ),
  d37 = list( median = 3,    min = 1,    max = 13,   n = 171,  source = "McAleavey (2022), doi: 10.1016/j.puhe.2022.06.023",              country = "Ireland",     subgroup = "Delta" ),
  d38 = list( mean = 4.4,    sd = 1.9,               n = 47,   source = "Zhang (2021), doi: 10.46234/ccdcw2021.148",                      country = "China",       subgroup = "Delta" ),
  
  # Each case's incubation period window length (onset - earliest possible exposure) treated as the upper bound of an interval-censored observation.
  # Lower bound set to 0 throughout -- Manually digitised from Fig S2 using daily gridlines; N=136.
  d40 = list(
    freq_lower = rep(0, 12),
    freq_upper = c( 2,  3,  4,  5,  6,  7,  8, 10, 11, 12, 14, 15),
    freq_count = c( 4, 30, 21, 10, 26, 14, 10,  5, 11,  1,  3,  1),
    subgroup   = "Delta",
    country    = "China",
    source     = "Li (2022), doi: 10.1371/journal.pntd.0010048"
  ),
  
  d42 = list( median = 4,    Q1 = 3,    Q3 = 7,      n = 42,   source = "Zeng (2023), doi: 10.3201/eid2904.220854",                       country = "Singapore",   subgroup = "Delta" ),
  d46 = list( mean = 5.3,    sd = 3.35,              n = 71,   source = "Luo (2023), doi: 10.46234/ccdcw2023.011",                        country = "China",       subgroup = "Delta" ),
  
  # --- Alpha ---
  d35 = list(
    # Fig 3. Contact tracing, Japan, Apr-May 2021. N501Y-confirmed Alpha, n=51.
    # Single known exposure date -> point observations, no interval censoring.
    # Digitised from density histogram; n=51, mean=4.92 vs reported 4.94.
    # Supersedes summary entry d35 (mean=4.94, sd=2.19, n=51).
    freq_value = c( 1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12),
    freq_count = c( 2, 5, 9, 9, 8, 6, 5, 3, 2,  1,  1),
    source   = "Tanaka (2022), doi: 10.3390/ijerph19106330",
    country  = "Japan",
    subgroup = "Alpha"
  ),
  
  # --- Beta ---
  d41 = list( median = 4.5,  min = 2,    max = 10,    n = 10,   source = "Investigation team (2021), doi: 10.2807/1560-7917.ES.2021.26.13.2100333",  country = "France", subgroup = "Beta" ),
  
  # --- Frequency table data ---
  d_bohmer_2020 = list(         # Table. N=12 cases, Bavaria Germany, Wildtype. Individual onset and infection date ranges extracted. 4 cases excluded: P6/P9/P11 (unknown exposure date), P15 (asymptomatic). Supersedes summary-stat d18 (same study).
    freq_lower = c(2, 3, 1, 2, 2, 4, 4, 2, 5, 4, 3, 7),
    freq_upper = c(3, 5, 1, 4, 2, 4, 4, 2, 5, 7, 6, 7),
    freq_count = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
    source = "B\u00f6hmer (2020), doi: 10.1016/S1473-3099(20)30314-5",
    country = "Germany",
    subgroup = "Wildtype"
  ),
  
  # Galmiche et al. (2023) ComCor study, France
  # Lancet Microbe 4:e409-17, doi:10.1016/S2666-5247(23)00005-8
  # N=20,413 total; integer-day counts reconstructed from reported 
  # mean and SD via gamma method of moments (truncated at 15 days 
  # per paper inclusion criteria). Self-reported data have a 7-day 
  # rounding artefact; gamma MOM fit approximates the corrected distribution.
  # Data extracted from paper Figure 2 using Claude Sonnet 4.6
  
  # Alpha (B.1.1.7), N=5133
  d_comcor_alpha = list(
    freq_value = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),
    freq_count = c(125,515,866,965,857,657,455,293,178,103,58,31,17,9,4),
    country = "France",
    subgroup = "Alpha",
    source = "Galmiche (2023), doi:10.1016/S2666-5247(23)00005-8"
  ),
  
  # Beta/Gamma (B.1.351/P.1), N=453
  d_comcor_beta_gamma = list(
    freq_value = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),
    freq_count = c(17,49,71,76,67,54,40,28,19,13,8,5,3,2,1),
    country = "France",
    subgroup = "Beta",
    source = "Galmiche (2023), doi:10.1016/S2666-5247(23)00005-8"
  ),
  
  # Delta (B.1.617.2), N=4606
  d_comcor_delta = list(
    freq_value = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),
    freq_count = c(209,654,912,887,706,495,318,191,110,60,32,17,9,4,2),
    country = "France",
    subgroup = "Delta",
    source = "Galmiche (2023), doi:10.1016/S2666-5247(23)00005-8"
  ),
  
  # Omicron (B.1.1.529/BA.1), N=2682
  d_comcor_omicron = list(
    freq_value = c(1  ,  2,  3,  4,  5,  6,  7, 8, 9,10,11,12,13),
    freq_count = c(234,576,643,509,332,192,102,51,24,11, 5, 2, 1),
    country = "France",
    subgroup = "Omicron",
    source = "Galmiche (2023), doi:10.1016/S2666-5247(23)00005-8"
  ),
  
  # Historical strain (D614G and earlier), N=7539
  d_comcor_historical = list(
    freq_value = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),
    freq_count = c(281,960,1421,1449,1195,864,570,351,206,116,63,33,17,9,4),
    country = "France",
    subgroup = "Wildtype",
    source = "Galmiche (2023), doi:10.1016/S2666-5247(23)00005-8"
  ),

  d51 = list(  # Omicron BA.1, 65 exposure windows from the public line list.
               # Four cases with no start of exposure are left out.
    freq_lower = c( 0,  0,  0,  1,  1,  1,  1,  1,  1,  1,  1,  1,  2,  2,  2,  2,  2,  2,  3,  3,  3,  3,  4,  4,  5,  6,  6,  6),
    freq_upper = c( 5,  6,  7,  3,  4,  5,  6,  7,  9, 10, 11, 13,  2,  3,  4,  5,  6, 10,  3,  4,  7, 10,  4,  6, 10,  6, 10, 13),
    freq_count = c( 2,  1,  1,  3,  8,  4,  8,  4,  3,  2,  1,  1,  2,  1,  1,  1,  3,  1,  5,  3,  1,  1,  2,  1,  1,  2,  1,  1),
    country = "Taiwan",
    subgroup = "Omicron",
    source = "Akhmetzhanov (2025), doi: 10.1111/irv.70171"
  ),
  d52 = list( mean = 2.6,    sd = 1.0,               n = 122,  source = "Ogata (2023), doi: 10.3201/eid2903.221360",                      country = "Japan",       subgroup = "Omicron" ),
  d53 = list( median = 3,    Q1 = 3,    Q3 = 4,      n = 64,   source = "Xu (2023), PMID: 37743272",                                      country = "China",       subgroup = "Omicron" ),   # BA.2
  d54 = list( median = 3,    Q1 = 2,    Q3 = 3.25,   n = 58,   source = "Xu (2023), PMID: 37743272",                                      country = "China",       subgroup = "Omicron" ),   # BF.7
  d55 = list( median = 4,    min = 0,   max = 11,    n = 164,  source = "Tan (2020), doi: 10.1017/S0950268820001995",                     country = "Singapore",   subgroup = "Wildtype" ),  # published values less the one day the paper adds
  d56 = list( median = 5,    Q1 = 4,    Q3 = 6,      n = 25,   source = "Jeong (2020), doi: 10.3346/jkms.2020.35.e333",                   country = "South Korea", subgroup = "Wildtype" ),
  d57 = list( median = 5.5,  Q1 = 3,    Q3 = 8,      n = 83,   source = "Pongpirul (2020), doi: 10.1371/journal.pntd.0008806",            country = "Thailand",    subgroup = "Wildtype" ),
  d58 = list(  # Jingzhou, exact date of close contact, Figure 2a
    freq_value = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 14, 16, 21, 22, 25),
    freq_count = c( 6,  2,  2,  5,  3,  6,  1,  1,  3,  4,  5,  1,  2,  1,  1,  1,  1),
    country = "China",
    subgroup = "Wildtype",
    source = "Zhao (2020), doi: 10.1016/j.jiph.2020.06.013"
  ),
  d59 = list(  # Shanghai, one chain of transmission, exposure and onset days from Figure 1
    freq_lower = c( 2,  3,  6,  8,  9, 13),
    freq_upper = c( 3,  4,  6,  9, 10, 14),
    freq_count = c( 2,  2,  2,  1,  1,  1),
    country = "China",
    subgroup = "Wildtype",
    source = "Kong (2020), doi: 10.1111/irv.12773"
  ),
  d60 = list(  # Tianjin department store cluster, infection and onset days from Figure 2
    freq_value = c( 2,  3,  5,  6,  7,  8,  9, 10, 11, 13),
    freq_count = c( 2,  4,  3, 10,  6,  3,  2,  1,  4,  1),
    country = "China",
    subgroup = "Wildtype",
    source = "Jiang (2021), doi: 10.1007/s11783-021-1386-6"
  ),
  # d61 to d65 are the Nanjing outbreaks, cases with a single exposure, n from Figure 2
  d61 = list( median = 6,    min = 2,   max = 12,    n = 18,   source = "Ma (2024), doi: 10.3389/fpubh.2024.1358577",                     country = "China",       subgroup = "Wildtype" ),
  d62 = list( median = 5,    min = 2,   max = 10,    n = 40,   source = "Ma (2024), doi: 10.3389/fpubh.2024.1358577",                     country = "China",       subgroup = "Delta" ),
  d63 = list( median = 3,    min = 2,   max = 6,     n = 15,   source = "Ma (2024), doi: 10.3389/fpubh.2024.1358577",                     country = "China",       subgroup = "Omicron" ),
  d64 = list( median = 3,    min = 1,   max = 6,     n = 44,   source = "Ma (2024), doi: 10.3389/fpubh.2024.1358577",                     country = "China",       subgroup = "Omicron" ),
  d65 = list( median = 2,    min = 1,   max = 7,     n = 93,   source = "Ma (2024), doi: 10.3389/fpubh.2024.1358577",                     country = "China",       subgroup = "Omicron" ),
  d66 = list( median = 5,    Q1 = 3,    Q3 = 7,      n = 65,   source = "Ma (2022), doi: 10.1016/j.ijid.2022.01.034",                     country = "China",       subgroup = "Delta" ),      # first positive test for the few without symptoms
  d67 = list( median = 6,    min = 1,   max = 14,    n = 27,   source = "Qiu (2020), doi: 10.1002/jmv.25975",                             country = "China",       subgroup = "Wildtype" ),   # local cases only, values from the preprint
  d68 = list( median = 6,    Q1 = 3,    Q3 = 10,     n = 84,   source = "Samrah (2021), doi: 10.2147/JMDH.S302891",                       country = "Jordan",      subgroup = "Wildtype" ),
  d69 = list( median = 5,    Q1 = 3,    Q3 = 8,      n = 100,  source = "Shiel (2021), doi: 10.1111/imj.15445",                           country = "Australia",   subgroup = "Wildtype" )   # from the earliest contact with a proven case
)


# Dengue ---------------------------------------------------------------------

# Underlying data based on VBD Systematic Review by Rudolph et al (2014)
# published in AJTMH: https://doi.org/10.4269/ajtmh.13-0403
# d10-d14 are from Chan et al (https://doi.org/10.1371/journal.pone.0050972)

datasets_Dengue <- list(
  d1 = list(       #Experimental human inoculation study, Philippines. Cases 1-6 and 9-10: intravenous blood inoculation; Case 11: mosquito bite (approximate). Case 6 prolonged incubation attributed by authors to probable relative immunity.
    freq_value = c(3.750, 2.792, 2.750, 2.500, 4.167, 7.000, 3.458, 2.500, 3.667),
    freq_count = c(1, 1, 1, 1, 1, 1, 1, 1, 1),
    country = "Philippines",
    subgroup = "inoculation",
    source = "Ashburn & Craig 1907, https://www.jstor.org/stable/30073165"
  ),
  d2 = list(            #Experimental human inoculation study, Sydney, Australia. Subcutaneous injection route throughout. Case 6 (15 days) excluded: congenital syphilis, authors noted very atypical incubation. Case 17 excluded: indeterminate onset.
    freq_value = c(8, 6.5, 10, 9, 7, 8, 5, 7, 4.792),
    freq_count = c(1, 1, 1, 1, 1, 1, 1, 1, 1),
    country = "Australia",
    subgroup = "inoculation",
    source = "Cleland (1919), doi: 10.1017/S0022172400007476"
  ),
  d3 = list(            #Experimental human inoculation and mosquito transmission study, Sydney, Australia. Subcutaneous injection route for inoculation cases. Mosquito cases via Stegomyia fasciata bites. Cases 6 and 7 attributed to first injection by authors; Case 9 to second injection. Case 17 onset taken as fever onset (~5.75 days); Case 29 onset taken as first symptoms (4d 21h). Mosquito Case IV (Wm.) interval-censored (bitten on two successive days).
    freq_lower = c(5.833, 5.75, 4.875, 6.667, 6.583, 6.583, 7.875, 8.125, 7.833, 8.542, 9, 8.5,
                   8.208, 9.417, 7.75, 5.208),
    freq_upper = c(5.833, 5.75, 4.875, 6.667, 6.583, 6.583, 7.875, 8.125, 7.833, 8.542, 9, 8.5,
                   8.208, 9.417, 7.75, 6.375),
    freq_count = rep(1, 16),
    country = "Australia",
    subgroup = "inoculation",
    source = "Cleland (1918), doi: 10.1017/S0022172400006690"
  ),
  d4 = list(
    # Table 2 as extracted by Chan (2012), doi: 10.1371/journal.pone.0050972,
    # Text S1. 41 observed values, then 6 volunteers with several feedings.
    freq_lower   = c(4.25, 4.25, 4.25, 4.5, 4.5, 4.5, 4.75, 4.75, 4.75, 4.75, 5,
                     5.25, 5.25, 5.25, 5.25, 5.25, 5.5, 5.5, 5.5, 5.5, 5.5, 5.5,
                     5.75, 5.75, 5.75, 6.25, 6.25, 6.5, 6.75, 6.75, 6.75, 7.25,
                     7.5, 7.5, 7.5, 7.75, 8.25, 8.25, 8.5, 9.25, 10,
                     4.25, 4.75, 5.5, 5.75, 6.5, 7.25),
    freq_upper   = c(4.25, 4.25, 4.25, 4.5, 4.5, 4.5, 4.75, 4.75, 4.75, 4.75, 5,
                     5.25, 5.25, 5.25, 5.25, 5.25, 5.5, 5.5, 5.5, 5.5, 5.5, 5.5,
                     5.75, 5.75, 5.75, 6.25, 6.25, 6.5, 6.75, 6.75, 6.75, 7.25,
                     7.5, 7.5, 7.5, 7.75, 8.25, 8.25, 8.5, 9.25, 10,
                     12.25, 14.75, 14.5, 17, 16.5, 18.25),
    freq_count   = rep(1, 47),
    country      = "Philippines",
    subgroup     = "mosquito bite",
    source       = "Siler (1926), https://archive.org/details/act3868.0029.001.umich.edu"
  ),
  d5 = list(
    freq_value   = c(6.50, 6.75, 7.25),
    freq_count   = c(1,   1,   1),
    country      = "Philippines",
    subgroup     = "inoculation",
    source       = "Siler (1926), https://archive.org/details/act3868.0029.001.umich.edu"
  ),
  d6 = list(       # exposure via single night under netting with infected Culex fatigans mosquitoes; exact bite time within night unknown
    freq_lower = c(4, 5, 6),
    freq_upper = c(4, 5, 6),
    freq_count = c(1, 1, 1),
    country    = "Lebanon",
    subgroup   = "inoculation",
    source     = "Graham (1903), https://wellcomecollection.org/works/psrzwk8h"
  ),
  d7 = list(       # single-bite cases (Walls, Vorhies, Herron) have equal bounds; re-bitten cases (Swartz, Mackinson, Werner, Colegrove, Bibeault) interval-censored with lower = days from second bite to onset, upper = days from first bite to onset
    freq_lower = c(5,  5,  5,  6,  7,  7,  9,  9),
    freq_upper = c(5,  15, 16, 6,  7,  17, 9,  20),
    freq_count = c(1, 1, 1, 1, 1, 1, 1, 1),
    country    = "Philippines",
    subgroup   = "mosquito bite",
    source     = "Schule PA (1928), doi: 10.4269/ajtmh.1928.s1-8.203"
  ),
  d8 = list(       # 1922 Texas epidemic; single bite event per case; IP measured to prodromal onset
    freq_value = c(4.08, 5.75, 6.17, 6.50),
    freq_count = c(1, 1, 1, 1),
    country    = "USA",
    subgroup   = "mosquito bite",
    source     = "Chandler (1923), doi: 10.4269/ajtmh.1923.s1-3.233"
  ),
  d9 = list(       # 1922 Texas epidemic; IP measured to prodromal onset; different route from mosquito bite cases
    freq_value = c(5.13, 5.79),
    freq_count = c(1, 1),
    country    = "USA",
    subgroup   = "inoculation",
    source     = "Chandler (1923), doi: 10.4269/ajtmh.1923.s1-3.233"
  ),
  
  d10 = list(
    # Blanc & Caminopetros (1930). Subcutaneous inoculation experiments in healthy
    # volunteers, Athens 1927-1929. Virulent human serum or mosquito homogenate
    # inoculated s.c.; onset of dengue symptoms recorded in days post-inoculation.
    # Authors note i.v. route gives shorter incubation; all i.v. cases excluded.
    # Some inocula include animal-passaged serum (Macaque, Callitriche) or carrier
    # admixtures (anti-amaryl serum, bile salts, etc.) but onset days fall within
    # the same range as direct serum inoculations and are included here.
    # Point observations: freq_value = days to symptom onset.
    # n = 24 individual observations extracted from experimental narratives
    # across Chapters I-IV; no summary table provided in original.
    freq_value = c( 5,  6,   7, 8,  9, 10),
    freq_count = c( 1,  1,  10, 3,  5,  1),
    source  = "Blanc (1930)",
    country = "Greece",
    subgroup = "inoculation"
  ),
  
  d11  = list(
    # Simmons, St. John & Reynolds (1931). Individual IIP observations extracted
    # by Funk et al. (2016) from Table 9/14 and experimental text descriptions.
    # Aedes aegypti or A. albopictus bite transmission only; experiments using
    # Culex, skin abrasion, or direct blood inoculation discarded.
    # n=75 point observations + 2 interval-censored (volunteers 52 and 92,
    # and one with IIP 2.25-12.25 days per Funk et al. Table S1).
    # Fractional days reflect time-of-day precision in original records.
    # DENV-1 designation is retrospective; Simmons used a single strain.
    # Individual values from Chan (2012), doi:10.1371/journal.pone.0050972, Text S1
    freq_lower = c(1, 2.25,
                   4, 4,
                   4.25, 4.25, 4.25,
                   4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5,
                   5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
                   5.25,
                   5.5, 5.5, 5.5, 5.5, 5.5, 5.5, 5.5,
                   6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
                   6.25, 6.25, 6.25, 6.25,
                   6.5, 6.5, 6.5,
                   7, 7, 7, 7,
                   7.5,
                   9,
                   9.25),
    freq_upper = c(13, 12.25,
                   4, 4,
                   4.25, 4.25, 4.25,
                   4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5, 4.5,
                   5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5,
                   5.25,
                   5.5, 5.5, 5.5, 5.5, 5.5, 5.5, 5.5,
                   6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
                   6.25, 6.25, 6.25, 6.25,
                   6.5, 6.5, 6.5,
                   7, 7, 7, 7,
                   7.5,
                   9,
                   9.25),
    freq_count = rep(1,77),
    source  = "Simmons (1931), Philippine Journal of Science 44:1-251",
    country = "Philippines",
    subgroup = "mosquito bite"
  ),
  
  d12 = list(
    # Snijders (1931). Three IIP observations as extracted by Chan et al. (2012),
    # doi:10.1371/journal.pone.0050972. Serotype not assigned.
    freq_lower = c(3, 5, 6),
    freq_upper = c(6, 5, 6),
    freq_count = c(1, 1, 1),
    source  = "Snijders (1931)"
  ),
  
  d13 = list(
    # CDC (1982). Five IIP observations (DENV-4), all interval-censored,
    # as extracted by Chan et al. (2012), doi:10.1371/journal.pone.0050972.
    freq_lower = c(0, 5, 5, 5, 5),
    freq_upper = c(6, 11, 11, 11, 11),
    freq_count = c(1, 1, 1, 1, 1),
    source  = "CDC (1982)"
  ),
  
  # Malison (1983). Five IIP observations (DENV-1), all interval-censored,
  # as extracted by Chan et al. (2012), doi:10.1371/journal.pone.0050972.
  # NOTE: Two observations have upper bounds of 123 and 129 days, which are
  # almost certainly exposure windows rather than biological incubation limits ==> Exclude
  
  
  # Vainio (2010). Seven IIP observations (DENV-1 and DENV-3 mixed),
  # all left-censored (minimum only, no upper bound reported), hence excluded.
  
  d14 = list(
    # Anderson (2011). Seven IIP observations (DENV-1), all interval-censored,
    # as extracted by Chan et al. (2012), doi:10.1371/journal.pone.0050972.
    freq_lower = c(3, 3, 4, 4, 6, 6, 7),
    freq_upper = c(10, 10, 11, 11, 13, 13, 14),
    freq_count = c(1, 1, 1, 1, 1, 1, 1),
    source  = "Anderson (2011)"
  ),

  d15 = list(  # Tokyo 2014, single-day visit to the park to illness onset
    freq_value = c( 2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 13),
    freq_count = c( 1,  3,  8, 18, 18, 12,  9,  6,  2,  1,  1),
    country = "Japan",
    subgroup = "mosquito bite",
    source = "Yuan (2019), doi: 10.1371/journal.pntd.0007468"
  )
)

# Yellow Fever ---------------------------------------------------------------------

# Underlying data based on VBD Systematic Review by Rudolph et al (2014)
# published in AJTMH: https://doi.org/10.4269/ajtmh.13-0403

datasets_YFV <- list(
  # the below is also contained in https://archive.org/details/yellowfeverepide00cart/page/6/mode/2up
  # there is data on 12 further cases which can't currently be accessed.
  # Reed (1902), Table II — Camp Lazear, mosquito bite
  # Incubation periods given to the half-hour; encoded as exact values
  d1 = list(
    freq_value = c(3.3958, 5.7083, 3.4792, 3.8125, 3.9583,
                   3.9375, 3.9792, 3.1042, 3.2500, 2.9167),
    freq_count = rep(1, 10),
    country    = "Cuba",
    subgroup   = "mosquito bite",
    source     = "Reed (1902), PMID: 20474139"
  ),
  # Reed (1902), Table III — Guitéras inoculation station, Havana
  # Incubation periods given as days + hours
  d2 = list(
    freq_value = c(3.4167, 4.2083, 3.1250, 5.1250,
                   3.7917, 3.8750, 5.8750, 3.0000),
    freq_count = rep(1, 8),
    country    = "Cuba",
    subgroup   = "mosquito bite",
    source     = "Reed (1902), PMID: 20474139"
  ),
  # Reed (1902), Table I — blood injection experiments
  # Only attack dates recorded (integer days); encoded as unit-width windows
  # Cases IV (2d) and XII (1d) flagged as uncertain due to implausibly short intervals
  # subcutaneous blood injection (0.5-2cc venous blood); integer-day resolution only, encoded as unit-width windows; cases IV (2d) and XII (1d) implausibly short, possibly date-recording artefacts
  d3 = list(
    freq_lower = c(3.5, 2.5, 1.5, 2.5, 4.5, 3.5, 3.5, 0.5),
    freq_upper = c(4.5, 3.5, 2.5, 3.5, 5.5, 4.5, 4.5, 1.5),
    freq_count = rep(1, 8),
    country    = "Cuba",
    subgroup   = "inoculation",
    source     = "Reed (1902), PMID: 20474139"
  )
)


# Flu ---------------------------------------------------------------------

# based on Ward et al systematic review (https://doi.org/10.1186/s12879-025-11933-z)

datasets_flu <- list(
  d1  = list( median = 4,    min = 2,    max = 8,    n = 17,    
              source = "Beigel (2005), doi: 10.1056/NEJMra052211",                        
              country = "Thailand",       
              subgroup = "H5N1" ),
  d2  = list( median = 3,    min = 2,    max = 4,    n = 10,    
              source = "Beigel (2005), doi: 10.1056/NEJMra052211",                        
              country = "Vietnam",       
              subgroup = "H5N1" ),
  d3  = list( median = 5,    min = 2,    max = 9.5,    n = 18,    
              source = "Huai (2008), doi: 10.3201/eid1411.080509",                        
              country = "China",       
              subgroup = "H5N1" ),
  d4  = list( freq_value = c(4,5,7),
              freq_count = c(4,2,2),    
              source = "Oner (2006), doi: 10.1056/NEJMoa060601",                        
              country = "Turkey",       
              subgroup = "H5N1" ),
  d5 = list(
    # Knight et al. (1965), Ann Intern Med 62:1307-25.
    # Individual incubation periods in 16 men with febrile illness after
    # experimental inoculation with A/Bethesda/10/63 (H2N2) virus.
    # Values extracted by Carrat et al. (2008), doi:10.1093/aje/kwm375, p.779.
    # Point observations only; no interval censoring.
    freq_value = c(1, 2, 3),
    freq_count = c(3, 9, 4),
    source  = "Knight (1965)",
    country = "USA",
    subgroup = "H2N2"
  ),
  d6 = list(
    # Moser et al. (1979). Influenza A/Texas/1/77 (H3N2) outbreak aboard a
    # delayed commercial airliner, Homer, Alaska, March 13-14, 1977.
    # Exposure: Sunday PM (March 13) during 3-hour ground delay with inoperative
    # ventilation. n=37 clinical cases (index case excluded); onset times read
    # from Figure 1 at AM/PM resolution. Each half-day slot = 12-hour interval.
    # Interval-censored in days (lower/upper bounds = slot edges).
    # Reported median onset 38 hours post-exposure, consistent with bulk at
    # 36-48h bin. Sartwell log-normal fit applied by authors (ref 6).
    # Note: one additional case not contacted was excluded from analysis.
    # This is also used in Ferguson et al (2005), doi: 10.1038/nature04017
    freq_lower = c(1.00, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50,
                   1.50, 1.50, 1.50, 1.50, 1.50, 1.50, 1.50,
                   2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
                   2.00, 2.00, 2.00, 2.00, 2.00,
                   2.50, 2.50, 2.50, 2.50,
                   3.00, 3.00,
                   3.50),
    freq_upper = c(1.50, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
                   2.00, 2.00, 2.00, 2.00, 2.00, 2.00, 2.00,
                   2.50, 2.50, 2.50, 2.50, 2.50, 2.50, 2.50, 2.50, 2.50,
                   2.50, 2.50, 2.50, 2.50, 2.50,
                   3.00, 3.00, 3.00, 3.00,
                   3.50, 3.50,
                   4.00),
    freq_count = rep(1,37),
    source  = "Moser (1979), doi: 10.1093/oxfordjournals.aje.a112781",
    country = "USA",
    subgroup = "Influenza A"
  ),
  d7  = list( median = 2,    min = 1,    max = 7,    n = 125,    
              source = "Cao (2009), doi: 10.1056/NEJMoa0906612",                        
              country = "China",       
              subgroup = "H1N1" ),
  d8  = list( median = 2,    Q1 = 1,    Q3 = 3,    n = 23,    
              source = "Shen (2012), doi: 10.1186/1743-422X-9-20",                        
              country = "China",       
              subgroup = "H1N1" ),
  d10 = list(
    # Lessler et al. (2009), N Engl J Med 361:2628-36, doi:10.1056/NEJMoa0906089.
    # Supplementary Table 1: n=134 doubly interval-censored incubation period
    # observations from 2009 H1N1 outbreak at a New York City school.
    # Approximation: onset midpoint S = (SL+SR)/2 used (SR-SL = 1 day for all
    # observations, so maximum error = 0.5 days). Lower bound = max(0, S-ER),
    # upper bound = S-EL. 129/134 lower bounds floored to 0 due to wide
    # exposure windows (EL=7.25, ER >= S_mid for most school-contact cases).
    # The authors' lognormal fit with the full doubly censored likelihood gives a
    # median of 1.4 days (95% CI 1.0 to 1.8) and 95% of cases by 2.2 days (1.7 to 2.6).
    freq_lower = c(
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 1.5, 2.5, 1.5, 0, 0, 0, 0,
      1.5, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0),
    freq_upper = c(
      9.5,  3.25, 3.25, 3.25, 1.25, 2.25, 3.25, 3.25, 2.5,  2.25,
      6.5,  3.25, 4.5,  3.25, 3.25, 5.5,  2.5,  5.5,  3.25, 4.25,
      3.25, 3.25, 5.25, 2.5,  3.5,  2.5,  5.25, 1.5,  2.5,  5.5,
      2.5,  3.25, 4.25, 2.25, 3.25, 3.25, 6.25, 3.25, 6.25, 4.25,
      3.25, 3.25, 2.25, 2.25, 2.25, 1.25, 2.25, 4.25, 3.25, 3.25,
      2.25, 3.25, 5.25, 3.25, 3.25, 3.25, 4.25, 3.25, 3.25, 2.25,
      6.25, 4.25, 2.25, 3.25, 11.25,3.25, 3.25, 3.25, 5.25, 3.25,
      3.25, 6.25, 3.25, 3.25, 4.25, 4.25, 6.25, 3.25, 5.25, 5.25,
      4.25, 3.25, 5.25, 2.25, 3.25, 4.25, 4.25, 2.25, 6.25, 3.25,
      7.25, 10.25,5.25, 3.25, 6.25, 5.25, 2.25, 5.25, 5.25, 2.25,
      2.25, 3.25, 3.25, 5.25, 4.25, 9.25, 3.25, 3.25, 3.25, 3.25,
      3.25, 2.25, 3.25, 4.25, 4.25, 4.25, 3.25, 3.25, 3.25, 2.25,
      4.25, 3.25, 3.25, 5.25, 4.25, 3.25, 3.25, 4.25, 4.25, 3.25,
      3.25, 2.25, 2.25, 4.25),
    freq_count = rep(1,134),
    source  = "Lessler (2009), doi: 10.1056/NEJMoa0906089",
    country = "USA",
    subgroup = "H1N1"
  ),
  d11  = list( mean = 1.9,    sd = 0.7,    n = 44,    
              source = "Canini (2011), doi: 10.1128/jvi.01318-10",                        
              country = "Mixed",       
              subgroup = "H1N1" ),
  # d10 & d11: Henle et al. 1946, J Immunol 52(2):145-165
  # DOI: https://doi.org/10.4049/jimmunol.52.2.145
  # Experimental inhalation challenge, febrile cases only
  # Interval-censored in 12-hour windows (hours converted to fractional days)
  # Lessler et al. 2009 (doi:10.1016/S1473-3099(09)70069-6) used n=61 Flu A, n=24 Flu B
  # from this source; their n=61 includes the 5 F-99 re-exposed subjects
  d12 = list(
    freq_lower   = c( 0.5417, 1.0417, 1.5417, 2.0417),
    freq_upper   = c( 1.0,    1.5,    2.0,    2.5   ),
    freq_count   = c( 35,     10,     13,     3     ),
    subgroup     = "Influenza A",
    country      = "USA",
    source       = "Henle (1946), doi: 10.4049/jimmunol.52.2.145"
  ),
  d13 = list(
    freq_lower   = c( 0.5417, 1.0417, 1.5417),
    freq_upper   = c( 1.0,    1.5,    2.0   ),
    freq_count   = c( 19,     3,      2     ),
    subgroup     = "Influenza B",
    country      = "USA",
    source       = "Henle (1946), doi: 10.4049/jimmunol.52.2.145"
  ),
  d14 = list(
    freq_lower = c(0.5),
    freq_upper = c(1),
    freq_count = c(54),
    subgroup     = "Influenza B",
    country = 'USA',
    source = "Francis (1944), Am J Public Health 34:317-334"
  ),

  d15 = list( median = 6,    min = 1,    max = 10,    n = 23,   # Table S1 of the paper not read
              source = "Li (2014), doi: 10.1056/NEJMoa1304617",
              country = "China",
              subgroup = "H7N9" ),

  d16 = list(  # published H5N6 cases with a single clear exposure
    freq_value = c( 1,  2,  3,  4,  5,  6,  8, 13),
    freq_count = c( 2,  3,  1,  2,  1,  1,  1,  1),
    source = "Li (2024), doi: 10.3389/fpubh.2024.1398365",
    country = "Mixed",
    subgroup = "H5N6"
  ),
  d17 = list(  # 1920 outbreak, exposure and onset windows as compiled by Lessler
               # (coarseDataTools fluA.inc.per). Virus type not established.
    expo_lower  = rep(0, 9),
    expo_upper  = c(1, 1, 1, 1, 2, 2, 3, 3, 4),
    event_lower = c(1, 2, 3, 4, 2, 3, 3, 5, 4),
    event_upper = c(2, 3, 4, 5, 3, 4, 4, 6, 5),
    freq_count  = c(8, 4, 4, 2, 3, 2, 2, 1, 1),
    source = "Armstrong (1921), in Lessler (2009), doi: 10.1016/S1473-3099(09)70069-6",
    country = "USA",
    subgroup = "Influenza A"
  ),
  d18 = list(  # haemodialysis patients, 12 of 15 exposed in hospital
    median = 4, min = 1, max = 7, n = 15,
    source = "Li (2010), doi: 10.1159/000320143",
    country = "China",
    subgroup = "H1N1"
  )
)


# Typhoid fever -----------------------------------------------------------
# datasets d1 - d13 based on Systematic Review by Awofisayo-Okuyelu et al (doi: 10.1186/s12879-018-3391-3)
# further datasets from PubMed search

datasets_typhoid <- list(
  d1 = list(  # Study 1 - Malaysia 2009
    freq_lower = c( 2,  5, 14, 17, 20),   # reported in three-day bins
    freq_upper = c( 5,  8, 17, 20, 23),
    freq_count = c( 1,  1,  1,  5,  4),
    country = "Malaysia",
    subgroup = 'Other',
    source = "Anita (2012), PMID: 22582542"
  ),
  
  d2 = list(  # Study 2 - USA 1960 (Louisiana wedding reception)
    freq_value = c( 7, 12, 14, 15, 16, 17, 18, 19, 20, 21, 22, 27, 29, 30, 31, 32, 34),
    freq_count = c( 1,  2,  1,  1,  4,  1,  4,  1,  4,  1,  1,  3,  2,  2,  2,  2,  1),
    country = "USA",
    subgroup = 'Catered meal',
    source = "Caraway (1961), PMID: 13690681"
  ),
  
  d3 = list(  # Study 3 - USA 1990
    # Picnic of 4 August 1990, week of onset (Figure 1), confirmed and probable
    # cases. First and last bins narrowed by the range of 6 to 29 days (Table 1).
    freq_lower = c( 6,  7, 14, 21, 28),
    freq_upper = c( 6, 13, 20, 27, 29),
    freq_count = c( 1,  7,  9,  5,  2),
    country = "USA",
    subgroup = 'Other',
    source = "Cot\u00e9 (1995), PMID: 8568020"
  ),
  
  d4 = list(  # Study 4 - Japan 2014
    freq_value = c(10, 14, 16, 17, 19, 27),
    freq_count = c( 1,  1,  1,  1,  2,  1),
    country = "Japan",
    subgroup = 'Other',
    source = "Kobayashi (2016), PMID: 26621565"
  ),
  
  d5 = list(  # Study 5 - Ivory Coast 2001
    freq_value = c( 9, 13, 14, 16, 18, 20, 21, 22, 23, 24, 25, 27, 29, 34),
    freq_count = c( 2,  1,  1,  2,  2,  1,  1,  1,  2,  3,  3,  2,  2,  1),
    country = "Ivory Coast",
    subgroup = 'Other',
    source = "Michel (2005), doi: 10.1007/s10654-005-7454-6"
  ),
  
  d6 = list(  # Study 6 - Experimental (Naylor 1983), Quailes 10^5, no TAB vaccine
    freq_value = c( 3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 21, 22, 23, 26, 27, 28, 29, 41),
    freq_count = c( 1,  1,  3, 11, 18, 16, 16, 12,  4,  1,  1,  2,  1,  1,  2,  1,  6,  1,  1,  1,  3,  3,  2,  1),
    country = "Mixed",
    subgroup = 'Experimental',
    source = "Naylor GR (1983), PMID: 6132187"
  ),
  
  # d7 = list(subgroup = 'catered meal'), # insufficient data, mean=20.6 days, range 4-50 days
    
  d8 = list(  # Study 8 - France 1997
    freq_value = c( 9, 10, 11, 16, 17, 17, 19, 20, 21, 22, 22, 23, 23, 24, 33),
    freq_count = c( 2,  1,  2,  5,  3,  2,  1,  1,  2,  4,  1,  1,  1,  1,  1),
    country = "France",
    subgroup = 'Catered meal',
    source = "Pradier (2000), PMID: 10947223"
  ),
  
  d9 = list(  # Study 9 - USA 1925 (Eaton Rapids)
    freq_value = c( 2,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 20, 21, 28, 41),
    freq_count = c( 1,  1,  3,  1,  1,  4,  2,  1,  4,  2,  1,  2,  1,  1,  4,  4,  1,  1),
    country = "USA",
    subgroup = 'Catered meal',
    source = "Ramsey (1926), PMID: 18011971"
  ),
  
  d10 = list(  # Study 10 - USA 1914
    freq_value = c( 3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 21, 23, 24, 25, 26, 29),
    freq_count = c( 1,  3, 12, 19, 13,  7,  2,  2,  5,  2,  2,  3,  2,  1,  1,  2,  2,  1,  1,  1,  1,  1),
    country = "USA",
    subgroup = 'Catered meal',
    source = "Sawyer (1914)"
  ),
  
  d11a = list(    # Time to microbiological and/or clinical diagnosis, dose 1
    median = 9,    Q1 = 6.5,    Q3 = 13,      n = 20,
    country = "Mixed",
    subgroup = 'Experimental',
    source = "Waddington (2014), doi: 10.1093/cid/ciu078"
  ),

  d11b = list(    # Time to microbiological and/or clinical diagnosis, dose 2
    median = 8,    Q1 = 6,    Q3 = 9,      n = 20,
    country = "Mixed",
    subgroup = 'Experimental',
    source = "Waddington (2014), doi: 10.1093/cid/ciu078"
  ),
  
  d12 = list(  # Study 12 - UK 1949
    freq_value = c( 6,  7,  8,  9, 10, 11, 12, 13, 17, 21),
    freq_count = c( 6,  4,  8,  9,  4,  3,  1,  4,  1,  1),
    country = "UK",
    subgroup = 'Other',
    source = "Moore (1950)"
  ),
  
  d13 = list(  # Study 13 - USA 1916
    freq_value = c( 5,  6,  7,  8,  9, 10, 11, 12),
    freq_count = c( 4,  7,  7,  1,  1,  1,  1,  1),
    country = "USA",
    subgroup = 'Other',
    source = "Cumming (1917)"
  ),
  
  d14 = list(  # children tasting unpasteurized milk during tours of a dairy farm 
    median=6, Q1=4, Q3=11, n=12,
    country = "USA",
    subgroup = 'Other',
    source = "Brooks (2012), doi: 10.1089/fpd.2011.0992"
  ),
  
  # d15 and d16 removed: exact copies of d6 (Naylor 1983) and d2 (Caraway 1961)

  d17 = list(  
    freq_value = c( 6,  7,  8,  9, 10, 11, 12, 13, 20),
    freq_count = c( 4,  5,  3,  5,  2,  1,  1,  1,  1),
    country = "UK",
    source = "Couper (1956), doi: 10.1016/S0140-6736(56)90818-2"
  ),
  
  # d18 removed: exact copy of d9 (Ramsey 1926)

  # Tried to parse data from Taylor et al unsuccessfully
  # "Taylor A Jr, Santiago A, Gonzalez-Cortes A, Gangarosa EJ (1974), Am J Epidemiol 100(2):150-57, doi: 10.1093/oxfordjournals.aje.a121330"

  d19 = list(  # Mankato, Minnesota waterborne
    freq_value = c( 5,  7,  8, 10, 11, 12, 14, 15, 16, 17, 18, 20, 29),
    freq_count = c( 2,  1,  2,  2,  1,  1,  1,  2,  1,  3,  3,  1,  1),
    country = "USA",
    subgroup = "Water",
    source = "Hill (cited in Miner JR, 1922), doi: 10.1093/infdis/31.3.296"
  ),
  
  d20 = list(  # Mississippi River excursion steamer waterborne
    freq_value = c( 7, 12, 14, 15, 16, 18, 20, 26, 37, 38),
    freq_count = c( 1,  1,  2,  2,  1,  1,  2,  1,  1,  1),
    country = "USA",
    subgroup = "Water",
    source = "Lumsden (cited in Miner JR, 1922), doi: 10.1093/infdis/31.3.296"
  ),

  d21 = list(  # Old Salem Chautauqua waterborne
    freq_lower = c( 7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 36, 37),
    freq_upper = c(10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 39, 40),
    freq_count = c( 1,  2,  3,  6, 16,  6, 10, 10, 16, 18,  9, 10, 11,  7, 10, 10,  9,  3,  3,  3,  2,  3,  2,  2,  1,  1,  4,  1,  1,  1),
    country = "USA",
    subgroup = "Water",
    source = "Ferguson (cited in Miner JR, 1922), doi: 10.1093/infdis/31.3.296"
  ),
  
  d22 = list(
    # Egoz et al. (1988). Waterborne typhoid outbreak, northern Israel, 1985.
    # 76 cases with onset July 24 to September 4; exposure date July 12 (11-hour
    # operation of contaminated well Afek 2). Incubation = onset date minus July 12.
    # One additional probable secondary case (onset September 5, day 55) excluded.
    # Summary statistics only; no individual-level or frequency data reported.
    # Note: authors discuss the long incubation in the context of low infective dose
    # (attack rate only 6.5/10,000), consistent with waterborne low-dose exposure.
    median = 22, min = 12, max = 40, n = 76,
    source  = "Egoz (1988), PMID 3215755",
    country = "Israel",
    subgroup = "Water"
  ),

  d23 = list(    # Time to diagnosis in the control arm, 24 of 31 diagnosed
    median = 6.0,    Q1 = 5.1,    Q3 = 7.8,      n = 24,
    country = "UK",
    subgroup = 'Experimental',
    source = "Jin (2017), doi: 10.1016/S0140-6736(17)32149-9"
  ),

  d24 = list(  # hotel breakfast of 13 June 1989 to onset of fever, guests, Figure 1.
               # The employee and the bar at 37 days (probably the secondary case) are left out.
    freq_value = c( 5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 28, 31),
    freq_count = c( 1,  2,  1,  6,  3,  1,  1,  1,  4,  2,  8,  4,  7,  5,  2,  5,  2,  2,  1,  3,  1,  2,  1,  1),
    country = "USA",
    subgroup = 'Catered meal',
    source = "Birkhead (1993), doi: 10.1093/infdis/167.5.1228"
  ),
  d25 = list(    # Time to diagnosis in the group challenged for the first time, 12 of 19 diagnosed
    median = 6.2,    min = 5.0,    max = 10.1,    n = 12,
    country = "UK",
    subgroup = 'Experimental',
    source = "Gibani (2020), doi: 10.1371/journal.pntd.0008783"
  ),
  d26 = list(    # supper on a floating restaurant, March 1998, confirmed and probable cases
    median = 21,    min = 10,    max = 38,    n = 27,
    country = "France",
    subgroup = 'Catered meal',
    source = "Valenciano (2000), Am J Epidemiol 152:934-939, PMID: 11092435"
  )
)


# Smallpox ----------------------------------------------------------------
# based on data from Nishiura et al (doi: 10.1016/j.ijheh.2007.10.003)

datasets_Smallpox <- list(
  d1 = list(  # London, 1864-91
    freq_value = c( 9, 10, 11, 12, 13, 14, 15, 16, 20),
    freq_count = c( 1,  5, 10, 11,  4,  3,  3,  1,  1),
    country = "UK",
    source = "Clinical Society (1892), Trans. Clin. Soc. Lond., 25 (1892), pp. S178-S211"
  ),

  d2 = list(  # New South Wales, 1913-15
    freq_value = c( 6,  8,  9, 10, 11, 12, 13, 14, 15, 16),
    freq_count = c( 1,  1,  2,  2,  3,  5,  3,  1,  6,  2),
    country = "Australia",
    source = "Robertson (1914), Minister for Trade and Customs, Melbourne (1914)"
  ),

  d3 = list(  # Berlin 1917 and London 1962
    freq_value = c( 9, 10, 11, 12, 13, 14, 15, 17),
    freq_count = c( 1,  4,  2,  2,  8,  5,  2,  1),
    country = "Mixed",
    source = "Friedmann (1920), Medizinalverwaltung, 10 (1920), pp. 576-622"
  ),

  # Table of individual cases, column totals 8 (3), 9 (3), 10 (6), 11 (10),
  # 12 (18), 13 (21), 14 (10), 15 (7), 17 (6), n = 84, less the Friedemann
  # row 12 (1), 13 (8), 14 (4), 15 (2), 17 (1), which is in d3.
  # Split into variola major (d4, 49) and variola minor (d5, 19). Ten cases
  # are timed from the first known contact. Time runs from contact to first
  # symptoms.
  d4 = list(  # compiled outbreak reports, 1927-60, variola major
    freq_value = c( 8,  9, 10, 11, 12, 13, 14, 15, 17),
    freq_count = c( 3,  3,  3,  5, 11, 10,  5,  5,  4),
    subgroup = "Variola major",
    country = "Mixed",
    source = "Downie (1972), World Health Organization, Geneva, WHO/SE/72.3"
  ),
  d5 = list(  # same report, variola minor (Innes 1953, de Jong 1956)
    freq_value = c(10, 11, 12, 13, 14, 17),
    freq_count = c( 3,  5,  6,  3,  1,  1),
    subgroup = "Variola minor",
    country = "Mixed",
    source = "Downie (1972), World Health Organization, Geneva, WHO/SE/72.3"
  ),

  d6 = list(  # London, about 1880-82, single exposure to first symptoms
    freq_value = c( 6,  8,  9, 11, 12, 13, 14),
    freq_count = c( 1,  1,  2,  1,  3,  2,  1),
    country = "UK",
    source = "Makuna (1883), PMCID: PMC5529839"
  ),
  d7 = list(  # Kweilin 1942-43, exposure to onset of symptoms (Table III)
    freq_value = c( 4,  6,  8, 10, 12, 13, 16),
    freq_count = c( 2,  1,  1,  3,  3,  3,  1),
    country = "China",
    source = "Su (1944), PMID: 29014048"
  ),
  d8 = list(  # Yugoslavia 1972, table of the length of incubation for 171 patients
    freq_value = c( 7,  8,  9, 10, 11, 12, 13, 14, 15, 16),
    freq_count = c( 1,  5, 20, 26, 39, 39, 27,  6,  7,  1),
    country = "Yugoslavia",
    source = "Litvinjenko (1973), World Health Organization, Geneva, WHO/SE/73.57"
  )
)


# Sensitivity-only datasets -----------------------------------------------

# Usable data that do not measure the same quantity as the main corpus, by
# pathogen. They are never part of the headline, only of the `with_sensitivity`
# analysis. `sensitivity` holds one or more names from .SENSITIVITY_REASONS and
# `note` the evidence. Keep them out of the pathogen's own list.

.SENSITIVITY_REASONS <- c(
  last_exposure   = "delay measured from the last exposure, not from infection",
  strain          = "strain or route of exposure differs from the main corpus",
  modelled        = "values come from a fitted model, not from observed cases",
  case_definition = "infection with the pathogen is not established",
  selected        = "cases were selected on the length of the delay",
  exposure_window = "each case is counted once per possible day of exposure",
  group_mean      = "a group mean stands in for the individual values",
  pooled          = "pooled public cases that may repeat cases held elsewhere",
  several_exposures = "most cases have several exposure dates and no single delay",
  exposure_doubt  = "the reported delays put the assumed exposure in doubt",
  exposure_unstated = "the day of exposure is assumed, not reported",
  overlap         = "cases may repeat cases held in another entry"
)

datasets_sensitivity <- list(
  Nipah = list(
    s1 = list(mean = 10.0, sd = 8.7, n = 49, country = 'Malaysia',
              sensitivity = c('last_exposure', 'strain'),
              note = "Time from last contact with pigs in cases who left the farm before onset; range 1 to 32 days",
              source = "Chong (2002), doi: 10.1017/s0317167100001785"),
    s2 = list(freq_value = c(2, 6, 9, 12, 21, 30), freq_count = rep(1, 6), country = 'Malaysia',
              sensitivity = c('last_exposure', 'strain'),
              note = "Kuala Lumpur Hospital, 6 of 18 patients. Time from last contact with pigs or the outbreak area",
              source = "Sim (2002), Neurol J Southeast Asia 7:13-18")
  ),
  # Figure 3 B to D, patients with several possible exposure days. Each bar is
  # the sum of 1/k over patients with k possible days, so bars sum to patients.
  # Bar heights taken from the vector figure, see corpus_corrections_applied.md.
  EVD = list(
    s1 = list(freq_lower = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 13, 15, 12, 22,  1),
              freq_upper = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 13, 15, 14, 29, 42),
              freq_count = c( 1,  1,  1,  1,  1,  1,  2,  1,  1,  1,  1,  1,  1,  1,  1,  4),
              country = 'Guinea', subgroup = 'West Africa', sensitivity = 'exposure_window',
              note = "20 patients, bars resolved into exact days, two short windows and four 42-day windows",
              source = "WHO Ebola Response Team (2014), doi: 10.1056/NEJMoa1411100, Figure 3B"),
    s2 = list(freq_value = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15,
                             16, 17, 18, 19, 20, 22, 25, 28, 29, 30, 31, 32, 33, 34, 39),
              freq_count = c( 3,  2,  4,  4,  5,  5,  5,  5,  5,  5,  6,  4,  3,  3,  2,
                              2,  2,  2,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1),
              country = 'Liberia', subgroup = 'West Africa', sensitivity = 'exposure_window',
              note = "79 patients, bar heights rounded to whole patients",
              source = "WHO Ebola Response Team (2014), doi: 10.1056/NEJMoa1411100, Figure 3C"),
    s3 = list(freq_value = c( 1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12,
                             13, 14, 15, 16, 17, 18, 23, 24, 25, 32, 35),
              freq_count = c( 3,  2,  2,  4,  2,  1,  3,  3,  3,  4,  4,  4,
                              1,  1,  1,  2,  1,  2,  1,  1,  1,  1,  1),
              country = 'Sierra Leone', subgroup = 'West Africa', sensitivity = 'exposure_window',
              note = "48 patients, bar heights rounded to whole patients",
              source = "WHO Ebola Response Team (2014), doi: 10.1056/NEJMoa1411100, Figure 3D")
  ),
  CCHF = list(
    s1 = list(freq_value = c(13, 14, 15, 15, 16, 20, 22, 23, 24, 27, 41, 53),
              freq_count = rep(1, 12), country = 'Turkey', subgroup = "tick-bite",
              sensitivity = 'selected',
              note = "The 12 cases with a delay above 12 days out of 312 tick-bite patients",
              source = "Kaya (2011), doi:10.1016/j.ijid.2011.03.007")
  ),
  Cholera = list(
    s1 = list(freq_value = c(47/24, 36/24), freq_count = c(29, 8), country = 'USA',
              subgroup = "O1 Classical", sensitivity = 'group_mean',
              note = "Volunteer challenge, classical biotype. Mean 47 hours in about 29 volunteers with mild diarrhoea and 36 hours in about 8 with cholera diarrhoea. No SD reported",
              source = "Hornick (1971), PMID: 5286453")
  ),
  MERS = list(
    s1 = list(median = 5.00, min = 2.0, max = 15.0, n = 92, country = 'Mixed', sensitivity = 'pooled',
              note = "Health-care workers among global public cases, April 2012 to July 2015, Korea included. n is the group size, not the number with a known exposure",
              source = "Liu (2016), doi: 10.1371/journal.pone.0149988"),
    s2 = list(median = 7.00, min = 3.0, max = 11.0, n = 128, country = 'Mixed', sensitivity = 'pooled',
              note = "Other cases from the same pooled series as s1",
              source = "Liu (2016), doi: 10.1371/journal.pone.0149988")
  ),
  SARS = list(
    s1 = list(median = 6.0, min = 1.0, max = 15.0, n = 98, subgroup = "Taiwan", country = "Taiwan",
              sensitivity = 'pooled',
              note = "Pooled public cases. n is the group size, not the number with a known exposure",
              source = "Liu (2016), doi: 10.1371/journal.pone.0149988"),
    # Table 1 by area. 161 of the 209 cases have several contact dates and
    # enter by a uniform assumption between first and last contact.
    s2 = list(mean = 3.62, sd = 2.82, n = 41, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Beijing", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s3 = list(mean = 2.93, sd = 1.23, n = 32, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Tianjin", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s4 = list(mean = 6.47, sd = 4.78, n = 60, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Hebei", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s5 = list(mean = 4.94, sd = 2.54, n =  9, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Shanxi", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s6 = list(mean = 7.17, sd = 3.64, n = 51, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Inner Mongolia", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s7 = list(mean = 4.08, sd = 2.18, n = 13, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Jilin", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s8 = list(mean = 3.75, sd = 1.77, n =  2, subgroup = "China", country = "China", sensitivity = 'several_exposures',
              note = "Hubei. The Fujian row (1 case, 4 days) is left out", source = "Cai (2006), doi: 10.1093/aje/kwj034"),
    s9 = list(freq_lower = c(13, 12, 0,  4,  5), freq_upper = c(20, 19, 7, 11, 12),
              freq_count = c( 1,  1, 1,  2,  1), subgroup = "Hong Kong", country = "Hong Kong",
              sensitivity = 'selected',
              note = "Family cluster reported for its long delays. Windows from onset to admission of the source, by date subtraction",
              source = "Chan (2004), PMID: 15626956"),
    s10 = list(median = 4.0, min = 1.0, max = 12.0, n = 70, subgroup = "China", country = "China",
              sensitivity = 'overlap',
              note = "Table 1, Guangdong row. The source of the cases is not given and they may be those of d1",
              source = "WHO (2003), WHO/CDS/CSR/GAR/2003.11, Guangdong")
  ),
  COVID_19 = list(
    s1 = list(median = 5.6, min = 1.35, max = 13.04, n = 19, country = "Vietnam",
              subgroup = "Wildtype", sensitivity = 'modelled',
              note = "Minimum and maximum are the fitted 2.5th and 97.5th percentiles",
              source = "Bui (2020), doi: 10.1371/journal.pone.0243889"),
    s2 = list(median = 6, Q1 = 3.3, Q3 = 10.0, n = 116, country = "China",
              subgroup = "Wildtype", sensitivity = 'modelled',
              note = "Abstract only. The analysis used a fitted model, so the values may not be sample statistics",
              source = "Sun (2021), PMID: 34758522"),
    s3 = list(median = 4, Q1 = 2, Q3 = 7, n = 291, country = "China",
              subgroup = "Wildtype", sensitivity = 'last_exposure',
              note = "Hospitalised cases to 29 January 2020. Counted from the latest exposure date where exposure was continuous",
              source = "Guan (2020), doi: 10.1056/NEJMoa2002032"),
    # 181 public case reports as analysed by the authors (their rules for missing
    # bounds, exposure from 1 December 2019). Each window runs from onset less
    # latest exposure to onset less earliest exposure, in whole days.
    s4 = list(freq_lower = c( 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
                              0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  1,  2,  2,  2,  2,  2,
                              2,  2,  2,  3,  3,  3,  3,  3,  3,  3,  3,  3,  3,  4,  4,  4,  4,  5,  5,  5,  5,  6,  6,  6,  7,  8, 11),
              freq_upper = c( 4,  5,  6,  7,  8,  9, 10, 12, 14, 16, 17, 20, 22, 35, 36, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52,
                             53, 54, 55, 56, 57, 59, 60, 61, 62, 82,  5,  8, 16, 50, 51, 53, 54, 55, 56, 57, 59, 65,  5,  6,  8, 52, 55,
                             56, 57, 58,  6,  7,  8, 15, 47, 48, 50, 53, 55, 56,  7,  9, 49, 54,  7, 55, 56, 59, 45, 51, 52, 49, 46, 34),
              freq_count = c( 1,  5,  8,  2,  2,  4,  2,  2,  1,  1,  1,  1,  1,  1,  1,  6,  2,  2,  2,  3,  2,  3,  1,  3,  7,  7,  9,
                              2, 16,  3,  4,  7,  1,  3,  3,  1,  1,  2,  1,  1,  1,  1,  4,  2,  1,  4,  1,  1,  1,  1,  1,  1,  2,  1,
                              3,  2,  1,  1,  1,  1,  1,  1,  1,  1,  2,  1,  1,  1,  2,  1,  1,  1,  2,  2,  1,  1,  1,  1,  1,  1,  1),
              country = "Mixed", subgroup = "Wildtype", sensitivity = 'pooled',
              note = "Publicly reported cases to February 2020, 86 detected in China. 132 have no stated start of exposure",
              source = "Lauer (2020), doi: 10.7326/M20-0504")
  ),
  Measles = list(
    s1 = list(freq_value = c(3, 5, 12, 17), freq_count = c(1, 1, 2, 2), country = "Lebanon",
              sensitivity = 'exposure_doubt',
              note = "Health care workers, mostly vaccinated, exposure to rash. Delays of 3 and 5 days are too short for the stated exposure",
              source = "Zmerli (2021), doi: 10.1016/j.infpip.2020.100105"),
    s2 = list(freq_value = c(9, 12, 13, 17), freq_count = rep(1, 4), country = "Japan",
              sensitivity = 'exposure_unstated',
              note = "Contacts of the index case of d15 on the ground. Delays are the authors', exposure dates are not given",
              source = "Tanaka (2025), doi: 10.1016/j.vaccine.2024.126652, Figure 1, contacts off the flight"),
    s3 = list(freq_value = c(8, 9, 10, 11, 12, 13, 14), freq_count = c(2, 3, 2, 6, 4, 3, 2),
              country = "Finland", sensitivity = 'exposure_unstated',
              note = "School cases of 1989 read from Figure 2, days since the onset of the index case. Onset is the day the person came down with measles",
              source = "Paunio (1998), doi: 10.1093/oxfordjournals.aje.a009588")
  ),
  Flu = list(
    s1 = list(median = 1.6, min = 0.4, max = 4.2, n = 79, country = "China",
              subgroup = "H1N1", sensitivity = 'modelled',
              note = "Median and limits come from a fitted distribution",
              source = "Wang (2012), doi: 10.1016/j.puhe.2011.11.008"),
    s2 = list(median = 4, min = 1, max = 12, n = 14, country = "China",
              subgroup = "H7N9", sensitivity = 'several_exposures',
              note = "13 of 14 have several exposure dates. Median 1 day from the last and 6.5 from the earliest exposure",
              source = "Zhou (2019), doi: 10.3201/eid2510.190117"),
    s3 = list(median = 3, min = 0, max = 3, n = 7, country = "China",
              subgroup = "H1N1", sensitivity = 'overlap',
              note = "Train outbreak, June 2009, one exposure date. Quarantined in the same months as the cases in d7",
              source = "Cui (2011), doi: 10.2188/jea.JE20100119"),
    s4 = list(median = 5, Q1 = 2, Q3 = 8, n = 62, country = "China",
              subgroup = "H7N9", sensitivity = 'overlap',
              note = "Patients of spring 2013 with a definite date of exposure to live poultry. Same epidemic as d15",
              source = "Gao (2013), doi: 10.1056/NEJMoa1305584")
  ),
  Mpox = list(
    s1 = list(freq_lower = c(10, 5), freq_upper = c(10, 10), freq_count = c(1, 1),
              country = "DRC", subgroup = 'I', sensitivity = 'strain',
              note = "Zaire 1983, contact to fever in patients 4 and 5. The other three have no dated contact",
              source = "Jezek (1986), doi: 10.1093/oxfordjournals.aje.a114328")
  ),
  RVF = list(
    s1 = list(freq_value = 3.08, freq_count = 1,
              country = "Kenya", sensitivity = 'strain',
              note = "One volunteer inoculated into the muscle with filtered virus, first symptoms after 74 hours.",
              source = "Daubney (1931), doi: 10.1002/path.1700340418")
  ),
  Smallpox = list(
    s1 = list(freq_value = c(8, 9, 10, 11, 12, 13, 14, 15, 17, 18, 19),
              freq_count = c(1, 7, 14,  9,  9,  8,  6,  2,  2,  1,  1),
              country = "Mixed", sensitivity = 'overlap',
              note = "Importations into Europe 1950 to 1971, cases with a contact of one day, Figure 1. Source outbreaks are not listed and may be in d3 to d5. Twelve cases are variola minor",
              source = "Mack (1972), doi: 10.1093/infdis/125.2.161")
  )
)
