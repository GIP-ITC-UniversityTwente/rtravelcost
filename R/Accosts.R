setGeneric("accosts", function(x, y, directions, ...)
  standardGeneric("accosts") )

setMethod("accosts",
          signature(x = "RasterLayer", y= "RasterLayer"),
          def = function(x, y, directions,
                         nblocks=1, rollX=0, rollY=0)
{
  return (.Taccost(x, y, directions, nblocks, rollX, rollY))

})

.Taccost <- function(x, y, directions, nblocks, rollX, rollY)
{
  ncols <- ncol(x)
  nrows <- nrow(x)
  xmin <- xmin(x)
  ymax <- ymax(x)

  nodataval <- -9999.0
  #startTime = Sys.time()

  #x[is.na(x)] <- nodataval

  #valsY = getValues(y)

  #Cells <- which(!is.na(getValues(y)))

  # Obtain the cells in the target raster where the values are nondatavalues
  # Cells <- which(getValues(y) != nodataval)

  # Obtain the row,col vector of the cells
  #pixels <- (doPixFromCell(ncols, Cells))
  #print(Sys.time() - startTime)
  #startTime = Sys.time()
  # Obtain the values of the cells
  #vals <- valsY[Cells]

  # create a matrix of the points and their values
  #points <- cbind(vals, pixels[, 2], pixels[, 1])

  #print(Sys.time() - startTime)

  # Call the c++ accost function
  # The result is a matrix of travel cost and catchments values
  print("Processing started!")
  print("###############################################")
  # Start the clock!
  startTime = Sys.time()
  result <- doAccost(getValues(x), getValues(y), nrows, ncols, nblocks, directions, xres(x), -yres(x), xmin(x), ymax(x), nodataval, isLonLat(x), rollX, rollY)
  # Stop the clock
  print(Sys.time() - startTime)
  print("Processing ended!")
  print("###############################################")


  # Create a rasterstack
  startTime = Sys.time()
  c1 <- as(x, 'RasterLayer')
  c1 <- setValues(c1, result[1,])

  c2 <- as(x, 'RasterLayer')
  c2 <- setValues(c2, result[2,])
  print(Sys.time() - startTime)

  # Replace the nodatavaues with infinite
  #c1[c1 == nodataval] <- NA
  #c2[c2 == nodataval] <- NA

  return(raster::stack(c1, c2))
}
