# In-memory example: the 6 x 7 grid of the README, with one target (id 10).
library(terra)
library(rtravelcost)

x <- rast(nrows = 6, ncols = 7, xmin = 0, xmax = 7, ymin = 0, ymax = 6,
          crs = "+proj=utm +zone=32 +units=m")
values(x) <- c(2, 2, 1, 1, 5, 5, 5,
               2, 2, 8, 8, 5, 2, 1,
               7, 1, 1, 8, 2, 2, 2,
               8, 7, 8, 8, 8, 8, 5,
               8, 8, 1, 1, 5, 3, 9,
               8, 1, 1, 2, 5, 3, 9)

# Targets: NA everywhere except the target cells, whose values are the target ids
y <- rast(x)
y[5, 6] <- 10

result <- accosts(x, y, directions = 4)
result  # SpatRaster with layers "cost" and "target"

plot(result$cost, main = "Accumulated cost (4 directions)")
text(result$cost, digits = 1)
