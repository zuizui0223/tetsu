for (n in c("black.casqued","white.thighed")) {
load(paste0("work/world_bird_gps/cameroon/",n,".RData"));a=get(n)
print(names(attributes(a)));print(attr(a,"crs_"));print(head(a[,c("x1_","y1_","t1_","ID","case_")],1));print(table(a$case_));print(attr(a$t1_,"tzone"))
d=as.data.frame(a); d=d[which(d$case_==TRUE),]
for(j in c("t1_","t2_")) d[[j]]=format(d[[j]],tz="UTC",format="%Y-%m-%dT%H:%M:%SZ")
write.csv(d[,c("ID","x1_","y1_","x2_","y2_","t1_","t2_")],paste0("work/world_bird_gps/cameroon/",n,".csv"),row.names=FALSE)
}
