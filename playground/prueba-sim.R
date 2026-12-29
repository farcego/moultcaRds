source("test.R")
source("validateMoult.R")

val <- valMoult(nSim = 1)
val$summary



system.time(
    val <- valMoult(nSim = 100, seed = 123)
)

val$summary

saveRDS(val, "valMoult.rds")

print(
    val$summary[, c(
        "scenario", "kind", "availability",
        "bias", "rmse", "obsBias",
        "sampleBias", "maxExact", "meanN"
    )],
    digits = 4,
    row.names = FALSE
)






s <- simMoult(
    n = 300,
    protocol = "muda2009",
    asym = .25,
    seed = 123
)

v <- valSim(s)

plot(v$ext, side = "R")
plot(v$ext, side = "L")


v$ext[v$ext$tract == "p",
      c("age", "side", "n", "nKnown", "prop")]


source("R/colSc.R")

colSc(c(0, .25, .5, .75, 1))

plot(v$ext, side = "L", groups = list(age = 4))
