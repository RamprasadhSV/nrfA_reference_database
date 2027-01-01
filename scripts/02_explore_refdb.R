# 02_explore_refdb.R
# I look at the reference tables with a few queries.
#
# Run: source("scripts/02_explore_refdb.R", echo = TRUE)

library(DBI)
library(RSQLite)

con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

# 1. Tables and columns
dbListTables(con)
for (t in dbListTables(con)) {
  cat("\n", t, ":", paste(dbListFields(con, t), collapse = ", "), "\n")
}

# 2. Source files
dbGetQuery(con, "SELECT name, doi, file, md5, downloaded FROM source")

# 3. Proteins per clade
dbGetQuery(con, "SELECT clade, COUNT(*) AS n FROM protein GROUP BY clade")

# 4. Proteins per phylum
dbGetQuery(con, "
  SELECT g.phylum_gtdb, COUNT(*) AS n
  FROM protein p JOIN genome g USING (accession)
  GROUP BY g.phylum_gtdb ORDER BY n DESC")

# 5. Genomes with more than one nrfA copy
dbGetQuery(con, "SELECT * FROM genome WHERE nrfA_copies > 1")

# 6. Protein length per clade
lengths <- dbGetQuery(con, "SELECT clade, length_aa FROM protein")
print(aggregate(length_aa ~ clade, data = lengths, FUN = summary))

dbDisconnect(con)
