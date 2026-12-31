# 12_view_database.R
# Look at my nrfA database inside RStudio: browse tables, draw the table diagram,
# and run one example query that uses links between tables.
#
# One-time install (then renv::snapshot()):
#   install.packages(c("dm", "dbplyr", "DiagrammeR"))
# Run: source("scripts/12_view_database.R", echo = TRUE)

library(DBI)
con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

# 1. Browse: list the tables with their row counts, and open two in the data viewer
tabs <- dbListTables(con)
print(data.frame(table = tabs,
                 rows = sapply(tabs, function(t) dbGetQuery(con, paste("SELECT COUNT(*) n FROM", t))$n),
                 row.names = NULL))
View(dbReadTable(con, "genome"))      # opens as a spreadsheet tab, sortable and searchable
View(dbReadTable(con, "asv_hit"))

# 2. Diagram: tell dm which column links which table, then draw it in the Viewer pane
library(dm)
library(dbplyr)      # dm needs it to read from the database
library(DiagrammeR)  # dm needs it to draw
db <- dm_from_con(con, learn_keys = FALSE)
db <- db |>
  dm_add_pk(source, source_id) |>
  dm_add_pk(genome, accession) |>
  dm_add_pk(protein, seq_id) |>
  dm_add_pk(amplicon_region, seq_id) |>
  dm_add_pk(sample, sample) |>
  dm_add_pk(asv, asv_id) |>
  dm_add_fk(protein, source_id, source) |>
  dm_add_fk(protein, accession, genome) |>
  dm_add_fk(amplicon_region, seq_id, protein) |>
  dm_add_fk(asv_hit, best_hit, amplicon_region) |>
  dm_add_fk(asv_hit, asv_id, asv) |>
  dm_add_fk(asv_count, asv_id, asv) |>
  dm_add_fk(asv_count, sample, sample)
print(dm_draw(db, view_type = "all", rankdir = "LR"))   # view_type = "keys_only" for a smaller picture

# 3. Example query across four tables: share of reads per best-hit phylum at each site
q <- dbGetQuery(con, "
  SELECT s.site, g.phylum_gtdb AS phylum, SUM(c.reads) AS reads
  FROM asv_count c
  JOIN sample  s ON s.sample   = c.sample
  JOIN asv_hit h ON h.asv_id   = c.asv_id
  JOIN protein p ON p.seq_id   = h.best_hit
  JOIN genome  g ON g.accession = p.accession
  GROUP BY s.site, g.phylum_gtdb")
q$percent <- round(100 * q$reads / ave(q$reads, q$site, FUN = sum), 1)
top <- q[q$percent >= 2, ]
print(top[order(top$site, -top$percent), ])

dbDisconnect(con)
