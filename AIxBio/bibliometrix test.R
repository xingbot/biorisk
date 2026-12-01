library(bibliometrix)
library(tidyverse)
library(dplyr)
library(igraph)

# Load Files
file = "aixbio_bib.csv.csv"

# First Dataframe
M <- convert2df(file,dbsource = "scopus",format = "csv")

# # Basic results
results <- biblioAnalysis(M, sep=";")
summary(results)

## Network Analysis - Collaboration by author. For author p and q, size of edge is number of papers p and q have written together.
AuCollabMatrix <- biblioNetwork(M, analysis = "collaboration", network = "authors", short=TRUE)
netCollab=networkPlot(AuCollabMatrix, 
                   normalize=NULL, #similarity index method set to default.
                   n=NULL, # plot all vertices
                   Title = "Collaboration Network - by author (1 or more collaborations)", 
                   type = "auto", 
                   remove.multiple=TRUE, 
                   label=TRUE,
                   labelsize=.5,
                   edgesize = 3, 
                   edges.min = 1,
                   remove.isolates = TRUE, 
                   halo=FALSE,
                   cluster="walktrap",
                   community.repulsion = .1,
                   size.cex = FALSE,
                   curved = TRUE,
                   noloops = TRUE)

## Network Analysis - Co-citation by reference. For p-q link, edge size is how many works cite both p and q
AuCoCMatrix <- biblioNetwork(M, analysis = "co-citation", network = "references", short=FALSE)
AuCoCMatrixClean <- clean_cocitation_labels(AuCoCMatrix)
netCoC=networkPlot(AuCoCMatrixClean, 
                normalize=NULL, #similarity index method set to default.
                n=NULL, # plot all vertices
                Title = "Co-citation Network - by reference (n=8)", 
                type = "auto", 
                size=5, 
                remove.multiple=TRUE, 
                label=TRUE,
                labelsize=1,
                edgesize = 3, 
                edges.min = 8,
                remove.isolates = TRUE, 
                halo=FALSE,
                cluster="walktrap",
                community.repulsion = .1,
                size.cex = FALSE,
                curved = TRUE,
                noloops = TRUE
)
# # Network Analysis - Coupling by references. For DOCUMENT p q, weight of edge is how many references are in common between p and q.
RefMatrix <- biblioNetwork(M, analysis = "coupling", network = "references", short = FALSE)
netref=networkPlot(RefMatrix, 
                normalize=NULL, #similarity index method set to default.
                n = NULL, # plot all vertices
                Title = "Coupling Network - by Reference (min = 10)", 
                type = "auto", 
                remove.multiple=TRUE, 
                label=TRUE,
                labelsize=0.7,
                edgesize = 1, 
                edges.min = 10,
                remove.isolates = TRUE, 
                halo=FALSE,
                cluster="walktrap",
                community.repulsion = .1,
                size.cex = FALSE,
                curved = TRUE,
                noloops = TRUE
)


# # Network Analysis - Coupling by author. For authors p and q, weight of edge is how many citations are in common between p and q.
AuMatrix <- biblioNetwork(M, analysis = "coupling", network = "authors", short=TRUE)
net=networkPlot(AuMatrix, 
                normalize=NULL, #similarity index method set to default.
                n = NULL, # plot all vertices
                Title = "Coupling Network - Authors (min=20)", 
                type = "auto", 
                remove.multiple=TRUE, 
                label=TRUE,
                labelsize=1,
                edgesize = 3, 
                edges.min = 20,
                remove.isolates = TRUE, 
                halo=FALSE,
                cluster="walktrap",
                community.repulsion = .05,
                size.cex = FALSE,
                curved = TRUE,
                noloops = TRUE
                )



###############################
# Cocitation Matrices by Year #
###############################

M23 <- M[M$PY < '2024', ]
M24 <- M[M$PY < '2025', ]
M25 <- M[M$PY < '2026',]

CoCM23 <- biblioNetwork(M23, analysis = "co-citation", network = "references", short=FALSE)
CoCM23 <- clean_cocitation_labels(CoCM23)

CoCM24 <- biblioNetwork(M24, analysis = "co-citation", network = "references", short=FALSE)
CoCM24 <- clean_cocitation_labels(CoCM24)

CoCM25 <- biblioNetwork(M25, analysis = "co-citation", network = "references", short=FALSE)
CoCM25 <- clean_cocitation_labels(CoCM25)

par(mfrow=c(1,3))

# Then create your three plots
networkPlot(CoCM23, normalize=NULL, n=NULL, Title = "Cocitations 2020-2023 (n≥3)", type = "auto", size=3, remove.multiple=TRUE, label=FALSE, labelsize=2, edgesize = 1, edges.min = 3, remove.isolates = TRUE, halo=FALSE, cluster="walktrap", community.repulsion = .1, size.cex = FALSE, curved = TRUE, noloops = TRUE)
networkPlot(CoCM24, normalize=NULL, n=NULL, Title = "Cocitations 2020-2024 (n≥7)", type = "auto", size=3, remove.multiple=TRUE, label=TRUE, labelsize=1, edgesize = 1, edges.min = 7, remove.isolates = TRUE, halo=FALSE, cluster="walktrap", community.repulsion = .1, size.cex = FALSE, curved = TRUE, noloops = TRUE)
networkPlot(CoCM25, normalize=NULL, n=NULL, Title = "Cocitations 2020-2025 (n≥13)", type = "auto", size=3, remove.multiple=TRUE, label=TRUE, labelsize=2, edgesize = 1, edges.min = 13, remove.isolates = TRUE, halo=FALSE, cluster="walktrap", community.repulsion = .1, size.cex = FALSE, curved = TRUE, noloops = TRUE)
# Reset when done
par(mfrow=c(1,1))

### author followup ###
## DATA COLLATION ##
# library(readr)
# setwd("/Users/xingbot/Library/CloudStorage/Box-Box/Minerva 4 - AI futures/Sub-projects/QW3 - BS AI/Bibliometrics/Author citation networks 2016-2026")
# author_track_1 <- read_csv("Dimensions-Publication-2026-03-30_15-26-10.csv", 
#                            skip = 1)
# author_track_2 <- read_csv("Dimensions-Publication-2026-03-30_18-28-31.csv", 
#                            skip = 1)
# author_track_3 <- read_csv("Dimensions-Publication-2026-03-30_19-26-22.csv", 
#                            skip = 1)
# author_track_4 <- read_csv("Dimensions-Publication-2026-03-31_16-04-52.csv", 
#                            skip = 1)
# author_track_5 <- read_csv("Dimensions-Publication-2026-03-31_16-08-08.csv", 
#                            skip = 1)
# 
# df_list <- list(author_track_1, author_track_2, author_track_3, author_track_4, author_track_5)
# author_track <- do.call("rbind", df_list)
# write.csv(author_track, file = "author_track.csv", row.names = FALSE)

## BIBFILE SETUP - LABOR INTENSIVE ##
# setwd("C:/Users/nicho/Documents")
file_followup <- "/Users/xingbot/Library/CloudStorage/Box-Box/Minerva 4 - AI futures/Sub-projects/QW3 - BS AI/Bibliometrics/Author citation networks 2016-2026/author_track.csv"
M_FU <- convert2df(file_followup,dbsource = "dimensions",format = "csv")
M_FU <- M_FU[M_FU$PY < '2026',]

### HOPKINS CLUSTER ### 
M_CHS <- M_FU %>%
  filter(str_detect(AU, "INGLESBY T|CICERO A|BLOOMFIELD D|GOMES G|MCKNIGHT R|PANNU J|ZHU AW"))

## EA CLUSTER 1 - NELSON ROSE YASSIF ###
EAcluster <- tibble(
  name = c("YASSIF J","WITTMANN B","WHEELER N","DIGGANS J","ISAAC C","CARTER S","JEFFERY N","CROOK O","LANGENKAMP M","ALEXANIAN T","FLYANGOLTS K","ROSE S","MOULANGE R","NELSON C")
)
EAcluster <- EAcluster %>%
  mutate(count = sapply(name, function(x) sum(str_detect(M_EA_1$AU, fixed(x)))))


M_EA_1 <- M_FU %>%
  filter(str_detect(AU, "YASSIF J|WITTMANN B|\\bWHEELER N\\b|\\bWHEELER NE\\b|DIGGANS J|ISAAC C|CARTER S|JEFFERY N|CROOK O|LANGENKAMP M|ALEXANIAN T|FLYANGOLTS K|\\bROSE S\\b|MOULANGE R|\\bNELSON C\\b"))
M_EA_pre <- M_EA_1[M_EA_1$PY < '2021', ]
M_EA_post <- M_EA_1[M_EA_1$PY > '2020', ]

# CURTIS S
# # # Basic results
results_CHS <- biblioAnalysis(M_CHS, sep=";")
results_EA1 <- biblioAnalysis(M_EA_1, sep=";")
S_CHS = summary(results_CHS, k = 10, pause = FALSE)
S_EA = summary(results_EA1, k=10, pause=FALSE)
# plot(x=results_CHS, k=10)

collab_chs <- biblioNetwork(M_CHS, analysis = "collaboration", network = "authors", short=FALSE)
FU_Collab <- networkPlot(collab_chs, 
                      normalize=NULL, #similarity index method set to default.
                      n=NULL, # plot all vertices
                      Title = "Collaboration Network - Johns Hopkins Sample", 
                      type = "auto", 
                      remove.multiple=TRUE, 
                      label=TRUE,
                      labelsize=.5,
                      edgesize = 3, 
                      edges.min = 3,
                      remove.isolates = TRUE, 
                      halo=FALSE,
                      cluster="walktrap",
                      community.repulsion = .5,
                      size.cex = FALSE,
                      curved = TRUE,
                      noloops = TRUE)

collab_EA <- biblioNetwork(M_EA_1, analysis = "collaboration", network = "authors", short=FALSE)
EA_Collab <- networkPlot(collab_EA, 
                         normalize=NULL, #similarity index method set to default.
                         n=NULL, # plot all vertices
                         Title = "Collaboration Network - EA Sample", 
                         type = "auto", 
                         remove.multiple=TRUE, 
                         label=TRUE,
                         labelsize=.5,
                         edgesize = 3, 
                         edges.min = 3,
                         remove.isolates = TRUE, 
                         halo=FALSE,
                         cluster="walktrap",
                         community.repulsion = .5,
                         size.cex = FALSE,
                         curved = TRUE,
                         noloops = TRUE)

collab_EA_pre <- biblioNetwork(M_EA_pre, analysis = "collaboration", network = "authors", short=FALSE)
collab_EA_post <- biblioNetwork(M_EA_post, analysis = "collaboration", network = "authors", short=FALSE)

EA_net_pre <- networkPlot(collab_EA_pre, 
                         normalize=NULL, #similarity index method set to default.
                         n=NULL, # plot all vertices
                         Title = "Collaboration - EA Sample - 2016-2021", 
                         type = "auto", 
                         remove.multiple=TRUE, 
                         label=TRUE,
                         labelsize=.5,
                         edgesize = 3, 
                         edges.min = 2,
                         remove.isolates = TRUE, 
                         halo=FALSE,
                         cluster="walktrap",
                         community.repulsion = .5,
                         size.cex = FALSE,
                         curved = TRUE,
                         noloops = TRUE)

EA_net_post <- networkPlot(collab_EA_post, 
                          normalize=NULL, #similarity index method set to default.
                          n=NULL, # plot all vertices
                          Title = "Collaboration - EA Sample - 2021-present", 
                          type = "auto", 
                          remove.multiple=TRUE, 
                          label=TRUE,
                          labelsize=.5,
                          edgesize = 3, 
                          edges.min = 3,
                          remove.isolates = TRUE, 
                          halo=FALSE,
                          cluster="walktrap",
                          community.repulsion = .5,
                          size.cex = FALSE,
                          curved = TRUE,
                          noloops = TRUE)
