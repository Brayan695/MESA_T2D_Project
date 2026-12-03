# Section 1: samples and batches. Who is in which Olink batch and metabolomics project, and how the batches differ
# in age, sex, race and field center.
# Outputs: tables 1_*.csv, figure 1_batches.png, summary/1_samples_batches.txt

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "0_omics_data_checks")
})
if (!exists("EDA_LOADED")) source(file.path(here, "load.R"))
open_summary("1_samples_batches")

say("## 1. Samples and batches")
say("metabolomics project is the same in all four methods: ",
    all(sapply(METHODS, function(m) identical(sinfo[[m]]$Project[match(ids, sinfo[[m]]$subject_id)], proj))))
t1 <- addmargins(table(olink_batch = batch, population = pop))
show(t1)
save_table(t1, "1_olink_batch_by_population")
t2 <- addmargins(table(metab_project = proj, population = pop))
show(t2)
save_table(t2, "1_metab_project_by_population")
t3 <- addmargins(table(metab_project = proj, olink_batch = batch))
show(t3)
save_table(t3, "1_metab_project_by_olink_batch")
desc <- data.table(olink_batch = batch, age, male = sex == "male", race)[
  , c(list(n = .N, mean_age = round(mean(age), 1), pct_male = round(100 * mean(male), 1)),
      as.list(round(100 * prop.table(table(factor(race, levels = unname(RACE)))), 1))), keyby = olink_batch]
show(desc)
save_table(desc, "1_olink_batch_characteristics")
t4 <- table(olink_batch = batch, site = site)
show(t4)
save_table(t4, "1_olink_batch_by_site")
t5 <- table(race = race, site = site)
show(t5)
save_table(t5, "1_race_by_site")

d1 <- data.table(site, batch, age)
p <- ggplot(d1, aes(site, fill = batch)) + geom_bar() + labs(title = "Olink batch by site", y = "people", fill = NULL) +
  ggplot(d1, aes(batch, age)) + geom_boxplot() + labs(title = "Age by Olink batch", x = NULL, y = "age at Exam 1")
save_plot(p, "1_batches", 11, 4)
close_summary()
