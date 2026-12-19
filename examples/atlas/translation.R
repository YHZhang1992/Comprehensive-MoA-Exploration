# Compare species-specific profiles after one-to-one feature matching.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/translation.R
# Requires: base R.

set.seed(1729)
out <- "atlas_translation"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

# Synthetic human and mouse contrasts. Both use condition B minus A.
n <- 150
human <- data.frame(h=paste0("H",1:n),h_delta=rnorm(n))
mouse <- data.frame(m=paste0("M",1:n),m_delta=.75*human$h_delta+rnorm(n,sd=.5))
map <- data.frame(h=c(human$h[1:140],"H1","H2"),m=c(mouse$m[1:140],"M2","M3"))
save_table(human,"human")
save_table(mouse,"mouse")
save_table(map,"orthologs")
one <- function(x) !duplicated(x) & !duplicated(x,fromLast=TRUE)
pairs <- map[one(map$h)&one(map$m),]
joined <- merge(merge(pairs,human,by="h"),mouse,by="m")
joined$concordant <- with(joined,sign(h_delta)==sign(m_delta))
stats <- data.frame(coverage=nrow(joined)/n,agreement=mean(joined$concordant),
                    spearman=cor(joined$h_delta,joined$m_delta,method="spearman"))
stopifnot(nrow(joined)==137,stats$spearman>0)
save_table(joined,"aligned")
save_table(stats,"summary")
print(stats)

