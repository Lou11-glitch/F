
library(neuralnet)
library(NeuralNetTools)
set.seed(12345678)

inputFile="geneScore.txt"   
setwd("")     

data=read.table(inputFile, header=T, sep="\t", check.names=F, row.names=1)
data=as.data.frame(t(data))

group=gsub("(.*)\\_(.*)", "\\2", row.names(data))
data$Normal=ifelse(group=="con", 1, 0)
data$IDD=ifelse(group=="treat", 1, 0)

fit=neuralnet(Normal+IDD~., data, hidden=5)
fit$result.matrix
fit$weight

pdf(file="neuralnet.pdf", width=10, height=8)
plotnet(fit)
dev.off()

net.predict=compute(fit, data)$net.result
net.prediction=c("con", "treat")[apply(net.predict, 1, which.max)]
predict.table=table(group, net.prediction)
predict.table
conAccuracy=predict.table[1,1]/(predict.table[1,1]+predict.table[1,2])
treatAccuracy=predict.table[2,2]/(predict.table[2,1]+predict.table[2,2])
paste0("Con accuracy: ", sprintf("%.3f", conAccuracy))
paste0("Treat accuracy: ", sprintf("%.3f", treatAccuracy))

colnames(net.predict)=c("con", "treat")
outTab=rbind(id=colnames(net.predict), net.predict)
write.table(outTab, file="neural.predict.txt", sep="\t", quote=F, col.names=F)


