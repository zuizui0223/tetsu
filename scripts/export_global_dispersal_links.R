args <- commandArgs(trailingOnly = TRUE)
load(args[1])
links <- subset(net.long, value > 0 & animal.class == "Aves",
                select = c(net.id, reg, animal.accepted.species, plant.accepted.species))
names(links) <- c("network", "region", "bird", "plant")
write.csv(unique(na.omit(links)), args[2], row.names = FALSE)
