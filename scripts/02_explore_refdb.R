# 02_explore_refdb.R
# Look inside the nrfA reference database built by scripts/01_build_nrfA_refdb.py.
# Run in RStudio with the nrfA_reference_db project open (the working directory is the project folder).

library(DBI)
library(RSQLite)

con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

# 1. Which tables are there, and which columns does each table have?
dbListTables(con)
for (t in dbListTables(con)) {
  cat("\n", t, ":", paste(dbListFields(con, t), collapse = ", "), "\n")
}

# 2. Where do the data come from? (provenance)
dbGetQuery(con, "SELECT name, doi, file, md5, downloaded FROM source")

# 3. How many proteins per clade?
dbGetQuery(con, "SELECT clade, COUNT(*) AS n FROM protein GROUP BY clade")

# 4. Which phyla carry nrfA? JOIN links protein to genome through 'accession'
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
