# Step 1a: the Step 1 population and its person-interval rows.
# Discovery participants (no diabetes at Exam 1) with a diabetes status at Exam 5 or 6, minus new cases on insulin alone
# (possible type 1) and minus people whose only status is at Exam 6 (interval of onset unknown). One row per interval a
# person went through: Exam 1 to 5 and Exam 5 to 6, with the interval length, the event, and the Exam 1 covariates.
# Output: summary/1_population.txt (counts only); the rows stay in memory for the next steps.

here <- local({   # folder of this script, so the scripts can find each other (works with Rscript and with Source in RStudio)
  a <- grep("^--file=", commandArgs(), value = TRUE)
  f <- if (length(a)) sub("^--file=", "", a[1]) else Filter(Negate(is.null), lapply(sys.frames(), `[[`, "ofile"))
  if (length(f)) dirname(normalizePath(f[[length(f)]])) else if (file.exists("setup.R")) getwd() else file.path(getwd(), "scripts", "1_molecule_selection")
})
if (!exists("S1_LOADED")) source(file.path(here, "load.R"))
open_summary("1_population")

d <- merge(merge(e1[subject_id %in% ids_all & population == "discovery"], e5, by = "subject_id", all.x = TRUE),
           e6, by = "subject_id", all.x = TRUE)
say("## Population and person-interval rows")
say(sprintf("discovery population with both omics: %d", nrow(d)))
fu <- d[!is.na(dm035c) | !is.na(dm036c)]
fu[, first_seen := fcase(dm035c %in% 2:3, 5L, dm036c %in% 2:3, 6L, default = NA_integer_)]
medicine_group <- function(dm, ins, ohga) fcase(dm == 2, "untreated", ohga %in% 1 & !(ins %in% 1), "oral", ohga %in% 1 & ins %in% 1,
                                                "insulin and oral", !(ohga %in% 1) & ins %in% 1, "insulin only", default = "treated, no drug")
fu[first_seen == 5, medicine := medicine_group(dm035c, insln5c, ohga5c)]
fu[first_seen == 6, medicine := medicine_group(dm036c, insln6c, ohga6c)]
say(sprintf("with diabetes status at Exam 5 or 6: %d; new cases %d; new cases on insulin alone (left out, possible type 1): %d",
            nrow(fu), sum(!is.na(fu$first_seen)), sum(fu$medicine %in% "insulin only")))
s1 <- fu[!(medicine %in% "insulin only")]
r1 <- s1[!is.na(dm035c)]                                   # status only at Exam 6: interval of onset unknown, left out
r2 <- r1[dm035c %in% 0:1 & !is.na(dm036c)]
pp <- rbind(data.table(subject_id = r1$subject_id, interval = 1L, length = r1$e15dyc / 365.25, event = as.integer(r1$dm035c %in% 2:3)),
            data.table(subject_id = r2$subject_id, interval = 2L, length = (r2$e16dyc - r2$e15dyc) / 365.25,
                       event = as.integer(r2$dm036c %in% 2:3)))
say(sprintf("status only at Exam 6 (left out): %d", nrow(s1) - nrow(r1)))
say(sprintf("rows with no interval length: %d (dropped)", sum(is.na(pp$length))))
pp <- pp[!is.na(length)]
people <- sort(unique(pp$subject_id))
cvr <- d[match(people, subject_id)]
pp[, idx := match(subject_id, people)]
pp[, `:=`(age = cvr$age1c[idx], sex = factor(c("female", "male")[cvr$sex1[idx] + 1]),
          race = factor(unname(RACE[as.character(cvr$race1c[idx])])), site = factor(unname(SITE[as.character(cvr$site1c[idx])])),
          bmi = cvr$bmi1c[idx],
          obatch = factor(ol$Batch[match(subject_id, ol$sidno)]),
          mproj = factor(sinfo$HILIC_Pos$Project[match(subject_id, sinfo$HILIC_Pos$subject_id)]))]
cov_ok <- complete.cases(pp[, .(age, sex, race, site, obatch, mproj, length)])
say(sprintf("rows with a missing covariate (dropped): %d", sum(!cov_ok)))
pp <- pp[cov_ok]
people <- sort(unique(pp$subject_id))
pp[, idx := match(subject_id, people)]
say(sprintf("Step 1 sample: %d people, %d rows, %d cases (%d in Exam 1-5, %d in Exam 5-6); interval length %.1f-%.1f and %.1f-%.1f years",
            length(people), nrow(pp), sum(pp$event), sum(pp$event[pp$interval == 1]), sum(pp$event[pp$interval == 2]),
            min(pp$length[pp$interval == 1]), max(pp$length[pp$interval == 1]), min(pp$length[pp$interval == 2]), max(pp$length[pp$interval == 2])))
say(sprintf("rows with BMI: %d of %d (BMI models use these)", sum(!is.na(pp$bmi)), nrow(pp)))
rm(ol)
invisible(gc())
close_summary()
