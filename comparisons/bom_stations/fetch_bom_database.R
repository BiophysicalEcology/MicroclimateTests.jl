# Fetches BoM 3-hourly station records for the frost stations from the BOM MySQL database
#   BOM_DB_HOST=... BOM_DB_USER=... BOM_DB_PASSWORD=... Rscript fetch_bom_database.R <station list file> data/bom_database
library(DBI)
args <- commandArgs(TRUE); st <- readLines(args[1]); out <- args[2]
con <- dbConnect(RMySQL::MySQL(), user = Sys.getenv("BOM_DB_USER"), password = Sys.getenv("BOM_DB_PASSWORD"),
                 host = Sys.getenv("BOM_DB_HOST"), dbname = "BOM", port = 3306)
hours <- c("00","03","06","09","12","15","18","21")
vars <- c("Station","Year","Month","Day","Tmin","Tmin_qual","Tmax","Tmax_qual",
  paste0("Tair", hours, "hrs"), paste0("Dewpoint", hours, "hrs"), paste0("Windspeed", hours, "hrs"), paste0("Cloud", hours, "hrs"))
d <- dbGetQuery(con, paste0("SELECT ", paste(vars, collapse=","), " FROM `All` WHERE Station IN (", st, ") AND Year BETWEEN 1989 AND 2009"))
write.csv(d, file.path(out, "bom_three_hourly.csv"), row.names = FALSE)
cat("rows", nrow(d), "\n")
soil <- dbGetQuery(con, paste0("SELECT Station, COUNT(*) n, SUM(T5cm09hrs IS NOT NULL) t5_09, SUM(T10cm09hrs IS NOT NULL) t10_09 FROM All_soil WHERE Station IN (", st, ") AND Year BETWEEN 1990 AND 2009 GROUP BY Station"))
print(soil[soil$t5_09 > 0, ])
dbDisconnect(con)
