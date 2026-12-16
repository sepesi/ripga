# ripgaplot.jl : plotting functions for
#   reference implementation of
#   Projective Geometric Algebra image test
#
# ripga is a Julia port of bivector.net's C++ reference
# implementation of projective geometric algebra
# available at https://bivector.net/tools.html
#

# bezlerp : Bezier Linear Interpolation
#
# arguments:
#  BCP1: Bezier Control Point matrix (each column is Euclidean dimension of Bezier curve Control Points)
#  TSM: Time Sample Matrix (stored in a Matrix{Float32}) for linear interpolation
#
# return value:
#  PC: Polynomial Coordinates (stored in a Matrix{Float32})
#
function bezlerp(BCP1::Matrix{Float32},TSM::Matrix{Float32})

   # Allocate buffer for return of Polynomial Coordinates in a Matrix{Float32}.
   nCoord = size(BCP1,2)
   nTS = size(TSM,2)
   PC = Matrix{Float32}(undef,nTS,nCoord)

   # for each coordinate in polynomial
   for iCoord = 1:nCoord
      PC[:,iCoord] = sum(TSM .* BCP1[:,iCoord],dims=1)'
   end

   return PC # each column of matrix holds a Euclidean dimension of polynomial coordinates
end # bezlerp()

# bez2poly : convert cubic Bezier curves into
#            rolled vectors of polynomial coordinates
#
# arguments:
#  BCP: Bezier Control Point matrix where each column contains all control points of Bezier curve
#  nT: number of sampling periods in each Bezier curve segment
#
# return value:
#  Vector{Vector{Float32}} where each "column" is a set of polynomial
#    coordinates rolled into a single vector
#
function bez2poly(BCP::Matrix{Float32}, nT::Int)

   # find start point and length of each contiguous Bezier curve
   Status = trunc.(Int16, BCP[end,:])
   Istart = findall(x -> (x & 1) == 1, Status)
   push!(Istart, length(Status)+1) # append data sentinel
   Ilength = diff(Istart)
   pop!(Istart) # remove data sentinel

   # initialize data
   TS = range(0f0, step=1f0/nT, length=nT) # define Time Samples
   TSM = Matrix{Float32}([(1 .- TS).^3 (3*TS) .* (1 .- TS).^2 3*TS.^2 .* (1 .- TS) TS.^3]') # TS Matrix
   VRP = Vector{Vector{Float32}}()   # initialize Vector of Rolled Polynomials
   nCoord = (size(BCP,1) & ~1) >> 2  # discount appended status field, divide by # of control points (4)
   # println("TSM: $TSM")

   # for each set of closed polynomials in BCP
   nPoly = length(Istart)
   for iPoly = 1:nPoly
     # println("iPoly $iPoly> start at $(Istart[iPoly]) with length $(Ilength[iPoly])")
     PC = Matrix{Float32}(undef, 0, 2) # initialize Polynomial Coordinates

     # for each cubic Bezier curve within the closed polynomial
     nCol = Ilength[iPoly]
     for iCol = 1:nCol
        # linear interpolate between control points of single Bezier curve (i.e., single column)
        iBez1 = Istart[iPoly] + iCol - 1
        BCP1 = reshape(BCP[1:end-1,iBez1],:,nCoord)
        # println("iBez1 $iBez1; iCol $iCol> $BCP1")
        PC1 = bezlerp(BCP1, TSM)
        # println("Bez curve $iBez1 matrix> $PC1")
        PC = vcat(PC, PC1)
     end

     # roll up PC (Polynomial Coordinates) into a single vector and push it onto VRP
     push!(VRP, PC[:])
   end

   return VRP
end # bez2poly()

# line2coord : convert PGA line to end point coordinates
#
# arguments:
#  L: PGA expression of a Line
#  BL: PGA expressions of four Border Lines (right, left, top, bottom)
#
# return value:
#  Matrix{Float32} coordinates of end points (x in row 1, y in row 2, ...)
#
function line2coord(L::Vector{Float32}, BL::Matrix{Float32})::Matrix{Float32}

   # calculate center and radius of Border Lines
   UR = BL[:,1] ^ BL[:,3]
   LL = BL[:,2] ^ BL[:,4]
   UL = BL[:,2] ^ BL[:,3]
   LR = BL[:,1] ^ BL[:,4]
   center = (UR & LL) ^ (UL & LR)
   radius = norm(center & UR)

   # determine intersection points of Line and Border Lines
   PI = L ^ BL
   PXY = toCoord(PI)

   # filter out intersection points outside of BL radius
   D = norm(center & PI)
   DCLOSE = D .<= radius
   return PXY[:,vec(DCLOSE)]
end # line2coord()

# image test
#
function itest()
   # define grid of plots
   fig = Figure(size=(1000,800));       # initialize the Figure (the trailing ; avoids display of blank Figure)
   ax11 = Axis(fig[1,1],
      autolimitaspect = 1,              # 1:1 is x:y screen length aspect ratio
	  title = "footprint from Bezier curves")
   ax12 = Axis(fig[1,2],
      autolimitaspect = 1,              # 1:1 is x:y screen length aspect ratio
	  title = "infinity symbol from Bezier curves")
   OLIM = Float32[                      # initial limits of outer rectangle
      0f0 -2f0;  # xy min               # outer limits will change as layout settles
      10f0 2f0;] # xy max
   ax21 = Axis(fig[2,1],
      autolimitaspect = 1,              # 1:1 is x:y screen length aspect ratio
      limits = NTuple{4,Float32}(OLIM), # specify plot limits
	  title = "diagonal lines intersecting rectangle")
   ax22 = Axis(fig[2,2],
      autolimitaspect = 1,              # 1:1 is x:y screen length aspect ratio
      limits = NTuple{4,Float32}(OLIM), # specify plot limits
	  title = "vertical lines intersecting rectangle")

   # determine dimension of Euclidean space (i.e., not including ideal dimension)
   nD = trailing_zeros(size(basis,1)) - 1 # -1 discounts ideal dimension

   # scale down size of Footprint by 200
   Footprint200 = copy(Footprint)
   Footprint200[1:end-1,:] ./= 200

   # if 2D Euclidean space
   if nD == 2
      # plot footprint
      VRP = bez2poly(Footprint200, 16)
      nVRP = length(VRP)
      for iVRP = 1:nVRP
         P = reshape(VRP[iVRP],:,2)'
         # println("polynomial $iVRP> $P")
         poly!(ax11,            # poly() is for plotting closed polygons
            P,                  # define the coordinates of the points in the closed polygon
            color=:black,       # specify the fill color of the closed polygon
            strokecolor=:black, # specify the border color
            strokewidth=1)      # specify the border width
	  end

      # plot infinity symbol
      VRP = bez2poly(Infinity, 16)
      nVRP = length(VRP)
      for iVRP = 1:nVRP
         P = reshape(VRP[iVRP],:,2)'
         # println("polynomial $iVRP> $P")
         poly!(ax12,            # poly() is for plotting closed polygons
            P,                  # define the coordinates of the points in the closed polygon
            color=:white,       # specify the fill color of the closed polygon
            strokecolor=:black, # specify the border color
            strokewidth=1,      # specify the dashed line outline
            linestyle=:dash)
         scatter!(ax12,         # scatter() is for showing the polynomial points
            P,
            marker=:circle,
            markersize=5,
            color=:black)
	  end

      # plot intersection of lines with rectangle(s)

      # draw inner rectangle to be intersected
      PMID = sum(OLIM, dims=1) ./ 2 # rectangle midpoint
      RR = diff(OLIM, dims=1) ./ 4  # Rectangle Range (x and y)
	  irect = stack([      # inner rectangle coordinates (columns of point coordinates)
         [RR[1];RR[2]],    # upper right coordinate x;y
         [-RR[1];RR[2]],   # upper left coordinate x;y
         [-RR[1];-RR[2]],  # lower left coordinate x;y
         [RR[1];-RR[2]],   # lower right coordinate x;y
         [RR[1];RR[2]]])   # upper right (again)
      irect .+= PMID'      # offset to middle of outer rectangle
      lines!(ax21,
         irect,
         color=:black,
         linestyle=:dash)
      BIR = stack([           # Border lines of Inner Rectangle (columns of lines)
         line(1,0,-irect[1]), # right
         line(1,0,-irect[3]), # left
         line(0,1,-irect[2]), # top
         line(0,1,-irect[6])])# bottom

      # reestablish outer rectangle limits now that layout has settled
      OLIM = ax21.finallimits[] # changes depending on layout
      BOR = stack([             # Border lines of Outer Rectangle (columns of lines)
         line(1,0,-OLIM.origin[1]-OLIM.widths[1]), # right
         line(1,0,-OLIM.origin[1]),                # left
         line(0,1,-OLIM.origin[2]-OLIM.widths[2]), # top
         line(0,1,-OLIM.origin[2])])               # bottom

      # define lines to intersect with inner and outer rectangles
      L = stack([        # Lines to do intersecting (columns of lines)
         line(-1,1,1),   # diagonal line 1 that misses inner rectangle
         line(-1,1,4),   # diagonal line 2 that intersects inner rectangle
         line(-1,1,14)]) # diagonal line 3 that misses outer rectangle
      C = [:red;:green;:blue] # Line colors

      # plot intersecting lines
      nL = size(L, 2)
      for iL=1:nL
         LEP = line2coord(L[:,iL],BOR) # Line End Points
         lines!(ax21,
            line2coord(L[:,iL],BOR),
            label = "line $iL",
            color = C[iL],
            linewidth = 3)
         if size(LEP,2) > 0
            scatter!(ax21, # show intersection points
               line2coord(L[:,iL],BIR),
               marker = :circle,
               markersize = 10,
               color = :black)
         end
      end
      axislegend(ax21)

      # replicate ax21 in ax22
      lines!(ax22,
         irect,
         color=:black,
         linestyle=:dash)
      L = stack([        # Lines to do intersecting (columns of lines)
         line(1,0,-2),   # vertical line 1 that misses inner rectangle
         line(1,0,-4),   # vertical line 2 that intersects inner rectangle
         line(1,0,-7.5)])# vertical line 3 that intersects inner rectangle
      nL = size(L, 2)
      for iL=1:nL
         LEP = line2coord(L[:,iL],BOR) # Line End Points
         lines!(ax22,
            line2coord(L[:,iL],BOR),
            label = "line $iL",
            color = C[iL],
            linewidth = 3)
         if size(LEP,2) > 0
            scatter!(ax22, # show intersection points
               line2coord(L[:,iL],BIR),
               marker = :circle,
               markersize = 10,
               color = :black)
         end
      end
      axislegend(ax22)
      
      save("./res/ripgaplot.png", fig)

   # else if 3D Euclidean space
   elseif nD == 3
      println("no 3D itest() available yet")

   # else if 4D Euclidean space
   elseif nD == 4
      println("no 4D itest() available yet")

   end
end # itest()
