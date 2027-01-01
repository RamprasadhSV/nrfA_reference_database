# 12_view_database.R
# I browse the tables of my database, draw how they are linked, and run one query
# across four tables.
#
# Run: source("scripts/12_view_database.R", echo = TRUE)

library(DBI)
con <- dbConnect(RSQLite::SQLite(), "database/nrfA_refdb.sqlite")

# 1. Row counts, and two tables in the data viewer
tabs <- dbListTables(con)
print(data.frame(table = tabs,
                 rows = sapply(tabs, function(t) dbGetQuery(con, paste("SELECT COUNT(*) n FROM", t))$n),
                 row.names = NULL))
View(dbReadTable(con, "genome"))
View(dbReadTable(con, "asv_hit"))

# 2. Diagram of the tables and their links
library(dm)
library(dbplyr)      # needed by dm
library(DiagrammeR)  # needed by dm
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
print(dm_draw(db, view_type = "all", rankdir = "LR"))

# 3. Share of reads per best-hit phylum at each site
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
