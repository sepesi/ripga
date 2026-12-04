# ripga3d.jl : reference implementation of 
# Projective Geometric Algebra for 3D
#
# This is a Julia port of pga3d.cpp, bivector.net's C++ 
# reference implementation of projective geometric algebra
# available at https://bivector.net/tools.html
#
using Printf
 
# define multivector basis names 
basis = [																# iField
 "1"     "# 1 scalar (specified as eu in vector form)"					#  1
 "e0"    "# 2 ideal plane (the plane at infinity)"						#  2
 "e1"    "# 3 Euclidean yz-plane (i.e., the x=0 plane)"					#  3
 "e2"    "# 4 Euclidean zx-plane (i.e., the y=0 plane)"					#  4
 "e3"    "# 5 Euclidean xy-plane (i.e., the z=0 plane)"					#  5
 "e01"   "# 6 ideal line x and the x translation bivector"				#  6
 "e02"   "# 7 ideal line y and the y translation bivector"				#  7
 "e03"   "# 8 ideal line z and the z translation bivector"				#  8
 "e12"   "# 9 z-axis line and bivector for rotation about z"			#  9
 "e31"   "#10 y-axis line and bivector for rotation about y"			# 10
 "e23"   "#11 x-axis line and bivector for rotation about x"			# 11
 "e021"  "#12 ideal point z (i.e., the point at infinity along z-axis)"	# 12
 "e013"  "#13 ideal point y (i.e., the point at infinity along y-axis)"	# 13
 "e032"  "#14 ideal point x (i.e., the point at infinity along x-axis)"	# 14
 "e123"  "#15 Euclidean point at origin (x=0,y=0,z=0)"					# 15
 "e0123" "#16 pseudoscalar (the entire 3D space)"]						# 16

# define basis multivectors
nField = 2^4+1 # 4 = 3 dimensions + extra dimension; trailing +1 is a status field
eu =    zeros(Float32, nField); eu[1] = 1
e0 =    zeros(Float32, nField); e0[2] = 1
e1 =    zeros(Float32, nField); e1[3] = 1
e2 =    zeros(Float32, nField); e2[4] = 1
e3 =    zeros(Float32, nField); e3[5] = 1
e01 =   zeros(Float32, nField); e01[6] = 1
e02 =   zeros(Float32, nField); e02[7] = 1
e03 =   zeros(Float32, nField); e03[8] = 1
e12 =   zeros(Float32, nField); e12[9] = 1
e31 =   zeros(Float32, nField); e31[10] = 1
e23 =   zeros(Float32, nField); e23[11] = 1
e021 =  zeros(Float32, nField); e021[12] = 1
e013 =  zeros(Float32, nField); e013[13] = 1
e032 =  zeros(Float32, nField); e032[14] = 1
e123 =  zeros(Float32, nField); e123[15] = 1
e0123 = zeros(Float32, nField); e0123[16] = 1

# alternative basis index ordering
e10 = -e01
e20 = -e02
e30 = -e03
e21 = -e12
e13 = -e31
e32 = -e23
e012 = -e021
e023 = -e032

# geometric product
function Base.:*(a::Vector{Float32},b::Vector{Float32})::Vector{Float32}
 res = similar(a)
 res[1]=b[1]*a[1]+b[3]*a[3]+b[4]*a[4]+b[5]*a[5]-b[9]*a[9]-b[10]*a[10]-b[11]*a[11]-b[15]*a[15]
 res[2]=b[2]*a[1]+b[1]*a[2]-b[6]*a[3]-b[7]*a[4]-b[8]*a[5]+b[3]*a[6]+b[4]*a[7]+b[5]*a[8]+b[12]*a[9]+b[13]*a[10]+b[14]*a[11]+b[9]*a[12]+b[10]*a[13]+b[11]*a[14]+b[16]*a[15]-b[15]*a[16]
 res[3]=b[3]*a[1]+b[1]*a[3]-b[9]*a[4]+b[10]*a[5]+b[4]*a[9]-b[5]*a[10]-b[15]*a[11]-b[11]*a[15]
 res[4]=b[4]*a[1]+b[9]*a[3]+b[1]*a[4]-b[11]*a[5]-b[3]*a[9]-b[15]*a[10]+b[5]*a[11]-b[10]*a[15]
 res[5]=b[5]*a[1]-b[10]*a[3]+b[11]*a[4]+b[1]*a[5]-b[15]*a[9]+b[3]*a[10]-b[4]*a[11]-b[9]*a[15]
 res[6]=b[6]*a[1]+b[3]*a[2]-b[2]*a[3]-b[12]*a[4]+b[13]*a[5]+b[1]*a[6]-b[9]*a[7]+b[10]*a[8]+b[7]*a[9]-b[8]*a[10]-b[16]*a[11]-b[4]*a[12]+b[5]*a[13]+b[15]*a[14]-b[14]*a[15]-b[11]*a[16]
 res[7]=b[7]*a[1]+b[4]*a[2]+b[12]*a[3]-b[2]*a[4]-b[14]*a[5]+b[9]*a[6]+b[1]*a[7]-b[11]*a[8]-b[6]*a[9]-b[16]*a[10]+b[8]*a[11]+b[3]*a[12]+b[15]*a[13]-b[5]*a[14]-b[13]*a[15]-b[10]*a[16]
 res[8]=b[8]*a[1]+b[5]*a[2]-b[13]*a[3]+b[14]*a[4]-b[2]*a[5]-b[10]*a[6]+b[11]*a[7]+b[1]*a[8]-b[16]*a[9]+b[6]*a[10]-b[7]*a[11]+b[15]*a[12]-b[3]*a[13]+b[4]*a[14]-b[12]*a[15]-b[9]*a[16]
 res[9]=b[9]*a[1]+b[4]*a[3]-b[3]*a[4]+b[15]*a[5]+b[1]*a[9]+b[11]*a[10]-b[10]*a[11]+b[5]*a[15]
 res[10]=b[10]*a[1]-b[5]*a[3]+b[15]*a[4]+b[3]*a[5]-b[11]*a[9]+b[1]*a[10]+b[9]*a[11]+b[4]*a[15]
 res[11]=b[11]*a[1]+b[15]*a[3]+b[5]*a[4]-b[4]*a[5]+b[10]*a[9]-b[9]*a[10]+b[1]*a[11]+b[3]*a[15]
 res[12]=b[12]*a[1]-b[9]*a[2]+b[7]*a[3]-b[6]*a[4]+b[16]*a[5]-b[4]*a[6]+b[3]*a[7]-b[15]*a[8]-b[2]*a[9]+b[14]*a[10]-b[13]*a[11]+b[1]*a[12]+b[11]*a[13]-b[10]*a[14]+b[8]*a[15]-b[5]*a[16]
 res[13]=b[13]*a[1]-b[10]*a[2]-b[8]*a[3]+b[16]*a[4]+b[6]*a[5]+b[5]*a[6]-b[15]*a[7]-b[3]*a[8]-b[14]*a[9]-b[2]*a[10]+b[12]*a[11]-b[11]*a[12]+b[1]*a[13]+b[9]*a[14]+b[7]*a[15]-b[4]*a[16]
 res[14]=b[14]*a[1]-b[11]*a[2]+b[16]*a[3]+b[8]*a[4]-b[7]*a[5]-b[15]*a[6]-b[5]*a[7]+b[4]*a[8]+b[13]*a[9]-b[12]*a[10]-b[2]*a[11]+b[10]*a[12]-b[9]*a[13]+b[1]*a[14]+b[6]*a[15]-b[3]*a[16]
 res[15]=b[15]*a[1]+b[11]*a[3]+b[10]*a[4]+b[9]*a[5]+b[5]*a[9]+b[4]*a[10]+b[3]*a[11]+b[1]*a[15]
 res[16]=b[16]*a[1]+b[15]*a[2]+b[14]*a[3]+b[13]*a[4]+b[12]*a[5]+b[11]*a[6]+b[10]*a[7]+b[9]*a[8]+b[8]*a[9]+b[7]*a[10]+b[6]*a[11]-b[5]*a[12]-b[4]*a[13]-b[3]*a[14]-b[2]*a[15]+b[1]*a[16]
 return res
end # geometric product (*)

# regressive product: vee operator (&, \vee)
function Base.:&(a::Vector{Float32},b::Vector{Float32})::Vector{Float32}
 res = similar(a)
 res[16]=a[16]*b[16]
 res[15]=a[15]*b[16]+a[16]*b[15]
 res[14]=a[14]*b[16]+a[16]*b[14]
 res[13]=a[13]*b[16]+a[16]*b[13]
 res[12]=a[12]*b[16]+a[16]*b[12]
 res[11]=a[11]*b[16]+a[14]*b[15]-a[15]*b[14]+a[16]*b[11]
 res[10]=a[10]*b[16]+a[13]*b[15]-a[15]*b[13]+a[16]*b[10]
 res[9]=a[9]*b[16]+a[12]*b[15]-a[15]*b[12]+a[16]*b[9]
 res[8]=a[8]*b[16]+a[13]*b[14]-a[14]*b[13]+a[16]*b[8]
 res[7]=a[7]*b[16]-a[12]*b[14]+a[14]*b[12]+a[16]*b[7]
 res[6]=a[6]*b[16]+a[12]*b[13]-a[13]*b[12]+a[16]*b[6]
 res[5]=a[5]*b[16]+a[8]*b[15]-a[10]*b[14]+a[11]*b[13]+a[13]*b[11]-a[14]*b[10]+a[15]*b[8]+a[16]*b[5]
 res[4]=a[4]*b[16]+a[7]*b[15]+a[9]*b[14] -a[11]*b[12]-a[12]*b[11]+a[14]*b[9] +a[15]*b[7]+a[16]*b[4]
 res[3]=a[3]*b[16]+a[6]*b[15]-a[9]*b[13]+a[10]*b[12]+a[12]*b[10]-a[13]*b[9]+a[15]*b[6]+a[16]*b[3]
 res[2]=a[2]*b[16]-a[6]*b[14]-a[7]*b[13]-a[8]*b[12] -a[12]*b[8] -a[13]*b[7]-a[14]*b[6]+a[16]*b[2]
 res[1]=a[1]*b[16]-a[2]*b[15]-a[3]*b[14]-a[4]*b[13] -a[5]*b[12] +a[6]*b[11]+a[7]*b[10]+a[8]*b[9]+a[9]*b[8]+a[10]*b[7]+a[11]*b[6]+a[12]*b[5]+a[13]*b[4]+a[14]*b[3]+a[15]*b[2]+a[16]*b[1]
 return res
end # regressive product; vee operator (&, \vee)

# inner product: dot operator (|)
function Base.:|(a::Vector{Float32},b::Vector{Float32})::Vector{Float32}
 res = similar(a)
 res[1]=b[1]*a[1]+b[3]*a[3]+b[4]*a[4]+b[5]*a[5]-b[9]*a[9]-b[10]*a[10]-b[11]*a[11]-b[15]*a[15]
 res[2]=b[2]*a[1]+b[1]*a[2]-b[6]*a[3]-b[7]*a[4]-b[8]*a[5]+b[3]*a[6]+b[4]*a[7]+b[5]*a[8]+b[12]*a[9]+b[13]*a[10]+b[14]*a[11]+b[9]*a[12]+b[10]*a[13]+b[11]*a[14]+b[16]*a[15]-b[15]*a[16]
 res[3]=b[3]*a[1]+b[1]*a[3]-b[9]*a[4]+b[10]*a[5]+b[4]*a[9]-b[5]*a[10]-b[15]*a[11]-b[11]*a[15]
 res[4]=b[4]*a[1]+b[9]*a[3]+b[1]*a[4]-b[11]*a[5]-b[3]*a[9]-b[15]*a[10]+b[5]*a[11]-b[10]*a[15]
 res[5]=b[5]*a[1]-b[10]*a[3]+b[11]*a[4]+b[1]*a[5]-b[15]*a[9]+b[3]*a[10]-b[4]*a[11]-b[9]*a[15]
 res[6]=b[6]*a[1]-b[12]*a[4]+b[13]*a[5]+b[1]*a[6]-b[16]*a[11]-b[4]*a[12]+b[5]*a[13]-b[11]*a[16]
 res[7]=b[7]*a[1]+b[12]*a[3]-b[14]*a[5]+b[1]*a[7]-b[16]*a[10]+b[3]*a[12]-b[5]*a[14]-b[10]*a[16]
 res[8]=b[8]*a[1]-b[13]*a[3]+b[14]*a[4]+b[1]*a[8]-b[16]*a[9]-b[3]*a[13]+b[4]*a[14]-b[9]*a[16]
 res[9]=b[9]*a[1]+b[15]*a[5]+b[1]*a[9]+b[5]*a[15]
 res[10]=b[10]*a[1]+b[15]*a[4]+b[1]*a[10]+b[4]*a[15]
 res[11]=b[11]*a[1]+b[15]*a[3]+b[1]*a[11]+b[3]*a[15]
 res[12]=b[12]*a[1]+b[16]*a[5]+b[1]*a[12]-b[5]*a[16]
 res[13]=b[13]*a[1]+b[16]*a[4]+b[1]*a[13]-b[4]*a[16]
 res[14]=b[14]*a[1]+b[16]*a[3]+b[1]*a[14]-b[3]*a[16]
 res[15]=b[15]*a[1]+b[1]*a[15]
 res[16]=b[16]*a[1]+b[1]*a[16]
 return res
end # inner product (|)

# outer product; wedge operator (^)
function Base.:^(a::Vector{Float32},b::Vector{Float32})::Vector{Float32}
 res = similar(a)
 res[1]=b[1]*a[1]
 res[2]=b[2]*a[1]+b[1]*a[2]
 res[3]=b[3]*a[1]+b[1]*a[3]
 res[4]=b[4]*a[1]+b[1]*a[4]
 res[5]=b[5]*a[1]+b[1]*a[5]
 res[6]=b[6]*a[1]+b[3]*a[2]-b[2]*a[3]+b[1]*a[6]
 res[7]=b[7]*a[1]+b[4]*a[2]-b[2]*a[4]+b[1]*a[7]
 res[8]=b[8]*a[1]+b[5]*a[2]-b[2]*a[5]+b[1]*a[8]
 res[9]=b[9]*a[1]+b[4]*a[3]-b[3]*a[4]+b[1]*a[9]
 res[10]=b[10]*a[1]-b[5]*a[3]+b[3]*a[5]+b[1]*a[10]
 res[11]=b[11]*a[1]+b[5]*a[4]-b[4]*a[5]+b[1]*a[11]
 res[12]=b[12]*a[1]-b[9]*a[2]+b[7]*a[3]-b[6]*a[4]-b[4]*a[6]+b[3]*a[7]-b[2]*a[9]+b[1]*a[12]
 res[13]=b[13]*a[1]-b[10]*a[2]-b[8]*a[3]+b[6]*a[5]+b[5]*a[6]-b[3]*a[8]-b[2]*a[10]+b[1]*a[13]
 res[14]=b[14]*a[1]-b[11]*a[2]+b[8]*a[4]-b[7]*a[5]-b[5]*a[7]+b[4]*a[8]-b[2]*a[11]+b[1]*a[14]
 res[15]=b[15]*a[1]+b[11]*a[3]+b[10]*a[4]+b[9]*a[5]+b[5]*a[9]+b[4]*a[10]+b[3]*a[11]+b[1]*a[15]
 res[16]=b[16]*a[1]+b[15]*a[2]+b[14]*a[3]+b[13]*a[4]+b[12]*a[5]+b[11]*a[6]+b[10]*a[7]+b[9]*a[8]+b[8]*a[9]+b[7]*a[10]+b[6]*a[11]-b[5]*a[12]-b[4]*a[13]-b[3]*a[14]-b[2]*a[15]+b[1]*a[16]
 return res
end # outer product; wedge operator (^)

# dual operator (!)
function Base.:!(a::Vector{Float32})::Vector{Float32}
 res = [reverse(a[1:end-1]); a[end]] # keep status field at end
 res[2:5] *= -1 # indices 2:5 are the reverse of indices 12:15
 return res
end

# reverse operator (~)
function Base.:~(a::Vector{Float32})
 res = copy(a)
 res[6:15] .*= -1
 return res
end

# conjugate
function conjugate(a::Vector{Float32})::Vector{Float32}
 res = copy(a)
 res[2:11] .*= -1
 return res
end

function normIdeal(a::Vector{Float32},nd::Int64=2)
 if nd == 2 # for area
  return sqrt(a[6]^2 + a[7]^2 + a[8]^2)
 else # for volume
  return sqrt(a[2]^2)
 end
end

# 3D cubic Bezier curves of left footprint
# NOTES:
# 1) There is one set of Bezier curve control points per column
# 2) Appended to the end of each column is a status field of flags:
#    bit 0: start of a group of columns (e.g., a group of adjacent curves)
#    bit 1: end point of an open Bezier curve (P0 specifies end point, P1/P2/P3 are not used)
#    bit 2: the group of columns makes a closed curve (the end connects to the beginning)
# 3) Each Bezier curve (i.e., each column) has 4 Bezier curve control points:
#    P0: start point
#    P1: mid control point
#    P2: mid control point
#    P3: end point
# 4) The first 10 columns in the following matrix specify the Bezier control points of the
#    outline of the toes, starting with the big toe (columns 1 and 2) and ending with the little
#    toe (columns 9 and 10).
# 5) The remaining 7 columns (columns 11 through 17) specify the Bezier control points of the
#    outline of the sole of the foot.
Footprint = Float32[  # centered 3D cubic Bezier control points of footprint (generated by Gemini)
#  1    2    3    4    5    6    7    8    9   10    11   12   13   14  15   16    17  # column numbers
  26   28    5    6  -11   -9  -25  -22  -37  -33    -6  -32  -38  -26  24   20    10; # P0 x
  42   12   15   -4   -2  -18  -17  -30  -30  -40   -22  -32  -40  -12  41   -4    18; # P1 x
  44   10   16   -5    0  -20  -14  -33  -26  -44   -32  -36  -39    8  42   -2    10; # P2 x
  28   26    6    5   -9  -11  -22  -25  -33  -37   -32  -38  -26   24  20   10    -6; # P3 x
  80  118   80  110   73  101   63   88   49   70  -120  -88   -4   48  69    0   -86; # P0 y
  78  120   79  111   71  103   61   90   46   73  -120  -64   22   59  67  -28  -104; # P1 y
 116   82  109   81   99   75   86   65   67   52  -108  -34   38   71  25  -60  -120; # P2 y
 118   80  110   80  101   73   88   63   70   49   -88   -4   48   69   0  -86  -120; # P3 y
   0    0    0    0    0    0    0    0    0    0     0    0    0    0   0    0     0; # P0 z
   0    0    0    0    0    0    0    0    0    0     0    0    0    0   0    0     0; # P1 z
   0    0    0    0    0    0    0    0    0    0     0    0    0    0   0    0     0; # P2 z
   0    0    0    0    0    0    0    0    0    0     0    0    0    0   0    0     0; # P3 z
 0x5    0  0x5    0  0x5    0  0x5    0  0x5    0   0x5    0    0    0   0    0     0; # status flags
]
Infinity = Float32[  # centered 3D cubic Bezier control points of infinity symbol
#  1    2  # column numbers
   0    0; # P0 x
   5   -5; # P1 x
   5   -5; # P2 x
   0    0; # P3 x
   0    0; # P0 y
   2    2; # P1 y
  -2   -2; # P2 y
   0    0; # P3 y
   0    0; # P0 z
   0    0; # P1 z
   0    0; # P2 z
   0    0; # P3 z
 0x5    0; # status flags
]

# index to grade lookup table
#
# Construction of 3D PGA index to grade lookup table (I2G):
#  Z = zeros(Int,16) # 16 is nBasis for 3D PGA
#  B = binomial.(4,0:4) # 4 is nD + 1, 0:4 is range of grades
#  BC = cumsum(B)[1:end-1] .+ 1 # B Cumulated
#  Z[BC] .= 1;
#  I2G = cumsum(Z)
#
function grade(i::Int)
 [0;1;1;1;1;2;2;2;2;2;2;3;3;3;3;4][i]
end

# convert Euclidean coordinates to PGA expression
function point(
 x::Number,
 y::Number,
 z::Number,isPointBased::Bool=false)::Vector{Float32}
 return isPointBased ?
  e0 + x*e1 + y*e2 + z*e3 :
  x*e032 + y*e013 + z*e021 + e123
end
function point(M::Matrix{Float32},isPointBased::Bool=false)::Matrix{Float32}
 nPoint = size(M,2) # M is coordinate Matrix where each column is a point
 res = Matrix{Float32}(undef, 16+1, nPoint) # nBasis is 16, +1 for appended status
 for iPoint=1:nPoint
  res[:,iPoint] = isPointBased ?
   M[1,iPoint]*e1 + M[2,iPoint]*e2 + M[3,iPoint]*e3 + e0 :
   M[1,iPoint]*e032 + M[2,iPoint]*e013 + M[3,iPoint]*e021 + e123
 end
 return res # each column of result matrix is a PGA expression of a point
end

# convert PGA expression to Euclidean coordinates
function toCoord(V::Vector{Float32},
 isPointBased::Bool=false)
 res = Vector{Float32}(undef, 3) # nD = 3
 res[1] = isPointBased ? V[3] : V[14] # e032 element is x component
 res[2] = isPointBased ? V[4] : V[13] # e013 element is y component
 res[3] = isPointBased ? V[5] : V[12] # e021 element is z component
 return res
end
function toCoord(M::Matrix{Float32},
 isPointBased::Bool=false)::Matrix{Float32}
 nPoint = size(M,2) # M is PGA Matrix, each column is PGA expression of point
 res = Matrix{Float32}(undef, 3, nPoint) # nD = 3
 for iPoint=1:nPoint
  res[1,iPoint] = isPointBased ? M[3,iPoint] : M[14,iPoint] # e032 element is x component
  res[2,iPoint] = isPointBased ? M[4,iPoint] : M[13,iPoint] # e013 element is y component
  res[3,iPoint] = isPointBased ? M[5,iPoint] : M[12,iPoint] # e021 element is z component
 end
 return res # each column of result matrix is a coordinate of a point
end

function plane(a::Number, b::Number, c::Number, d::Number)::Vector{Float32}
 return a*e1 + b*e2 + c*e3 + d*e0
end

function circle(t::Number, radius::Number, line::Vector{Float32})
 return rotor(t*2*pi,line) * translator(radius,e1*e0)
end

function torus(s::Number, t::Number,  
 r1::Number, l1::Vector{Float32},
 r2::Number, l2::Vector{Float32})
 return circle(s,r2,l2) * circle(t,r1,l1)
end

# unit test
# arguments:
# - nLoop repeats a section of the PGA calculations for benchmarking
# - flgMathSyntax set to true tests ga macro
# usage notes:
# - @time utest(1) checks on whether the unit test
# exactly matches the expected output. The
# comparison ends with the printing of the
# number of tests in the unit test that don't match.
# 0 indicates success of the unit test.
# - @time utest(1,true) calculates the geometric
# objects using math syntax.
# - @btime utest() is a test for execution speed of ripga2d.jl.
#   (NOTE: requires using BenchmarkTools)
function utest(nLoop=100, 
  flgMathSyntax::Bool=false)

 # allocate some multivectors
 nField         = size(basis,1)+1 # +1 is for status field
 axis_z         = Vector{Float32}(undef,nField)
 origin         = Vector{Float32}(undef,nField)
 px             = Vector{Float32}(undef,nField)
 line0          = Vector{Float32}(undef,nField)
 p              = Vector{Float32}(undef,nField)
 rot            = Vector{Float32}(undef,nField)
 rot_point      = Vector{Float32}(undef,nField)
 rot_line0      = Vector{Float32}(undef,nField)
 rot_plane      = Vector{Float32}(undef,nField)
 point_on_plane = Vector{Float32}(undef,nField)
 to             = Vector{Float32}(undef,nField)
 point_on_torus = Vector{Float32}(undef,nField)
 tst1           = Vector{Float32}(undef,nField)
 tst2           = Vector{Float32}(undef,nField)

 B =  [eu e0 e1 e2 e3 e01 e02 e03 e12 e31 e23 e021 e013 e032 e123 e0123]
 BR = [e0123 e123 e032 e013 e021 e23 e31 e12 e03 e02 e01 e3 e2 e1 e0 eu]
 BBR = geoprodset(B[1:end-1,:],BR[1:end-1,:])
 
 for iLoop = 1:nLoop
  if flgMathSyntax == false
   # geometric objects in programming syntax
   (nLoop == 1) && println("  # calculated with programming syntax")
   axis_z = e1 ^ e2
   origin = axis_z ^ e3
  
   px = point(1, 0, 0)
   line0 = origin & px
   p = plane(2,0,1,-3)
   rot = rotor(pi/2, e1*e2)
   rot_point = rot * px * ~rot
   rot_line0 = rot * line0 * ~rot
   rot_plane = rot * p * ~rot
   point_on_plane = (p | px) * p
   to = torus(0,0, 0.25,e1*e2, 0.6,e1*e3)
   point_on_torus = to * e123 * ~to
  
   tst1 = e0 - 1
   tst2 = 1 - e0
  
  else # flgMathSyntax == true
   # geometric objects in math syntax
   (nLoop == 1) && println("  # calculated with math syntax")
   axis_z = ga"e1 ∧ e2"
   axis_z = ga"e1 ∧ e2"
   origin = ga"axis_z ∧ e3"
   
   px = point(1, 0, 0)
   line0 = ga"origin ∨ px"
   p = plane(2, 0, 1,-3)
   rot = ga"rotor(pi/2, e1 e2)"
   rot_point = ga"rot px ~rot"
   rot_line0 = ga"rot line0 ~rot"
   rot_plane = ga"rot p ~rot"
   point_on_plane = ga"(p⋅px) p"
   to = ga"torus(0,0, 0.25,e1 e2, 0.6,e1 e3)"
   point_on_torus = ga"to e123 ~to"
   
   tst1 = e0 - 1
   tst2 = 1 - e0
  end # flgMathSyntax
 end # iLoop
 
 # if verbose/slow output of unit test results wanted
 if nLoop == 1
  nError = 0
  
  S = Matrix{String}(undef,20,3) # 3 columns:
  S[1,1] = " point          : "  #  1) label
  S[1,2] = toStr(px)             #  2) toStr() or toStr1()
  S[1,3] = "e032 + e123"         #  3) expected string

  S[2,1] = " line0          : "
  S[2,2] = toStr(line0)
  S[2,3] = "-e23"
  
  S[3,1] = " plane          : "
  S[3,2] = toStr(p)
  S[3,3] = "-3e0 + 2e1 + e3"
  
  S[4,1] = " rotor          : "
  S[4,2] = toStr(rot)
  S[4,3] = "0.7071068 + 0.7071068e12"
  
  S[5,1] = " rotated point  : "
  S[5,2] = toStr(rot_point)
  S[5,3] = "-0.9999999e013 + 0.9999999e123"
  
  S[6,1] = " rotated line0  : "
  S[6,2] = toStr(rot_line0)
  S[6,3] = "0.9999999e31"
  
  S[7,1] = " rotated plane  : "
  S[7,2] = toStr(rot_plane)
  S[7,3] = "-3e0 - 2e2 + 0.9999999e3"
  
  S[8,1] = " point on plane : "
  S[8,2] = toStr(normalize(point_on_plane))
  S[8,3] = "0.2e021 + 1.4e032 + e123"
  
  S[9,1] = " point on torus : "
  S[9,2] = toStr(point_on_torus)
  S[9,3] = "0.85e032 + e123"
  
  S[10,1]= " toStr test 1   : "
  S[10,2]= toStr(tst1)
  S[10,3]= "-1 + e0"
  
  S[11,1]= " toStr test 2   : "
  S[11,2]= toStr(tst2)
  S[11,3]= "1 - e0"
  
  S[12,1]= " point test     : "
  S[12,2]= toStr(point(5,6,7))
  S[12,3]= "7e021 + 6e013 + 5e032 + e123"
  
  S[13,1]= " toCoord        : "
  S[13,2]= string(toCoord(point(5,6,7)))
  S[13,3]= "Float32[5.0, 6.0, 7.0]"
  
  S[14,1]= " point test 2   : "
  S[14,2]= string(toCoord(point([5f0 10f0; 6f0 11f0; 7f0 12f0])))
  S[14,3]= "Float32[5.0 10.0; 6.0 11.0; 7.0 12.0]"
  
  S[15,1]= " !!e01          : "
  S[15,2]= toStr(!!e01)
  S[15,3]= "e01"
  
  S[16,1]= " !!e3           : "
  S[16,2]= toStr(!!e3)
  S[16,3]= "-e3"
  
  S[17,1]= " !!!!e3         : "
  S[17,2]= toStr(!!!!e3)
  S[17,3]= "e3"

  S[18,1]= " BBR[end,:]     : "
  S[18,2]= toStr(BBR[end,:])
  S[18,3]= "1 + e0 + e1 + e2 + e3 + e01 + e02 + e03 + e12 + e31 + e23 - e021 - e013 - e032 - e123 + e0123"

  S[19,1]= " min(ZBBR)      : "
  S[19,2]= string(minimum(BBR[1:end-1,:][:]))
  S[19,3]= "0.0"

  S[20,1]= " max(ZBBR)      : "
  S[20,2]= string(maximum(BBR[1:end-1,:][:]))
  S[20,3]= "0.0"
  
  # print unit test results
  #  'x' in first column denotes tests with errors
  nTest = size(S,1)
  for iTest = 1:nTest
   isError = S[iTest,2] != S[iTest,3]
   xChar = isError ? 'x' : ' '
   println(xChar * S[iTest,1] * S[iTest,2])
   if isError
    println(' ' * S[iTest,1] * S[iTest,3])
    nError += 1
   end
  end
  
  return nError # return unit test results
 end
end # ripga3d utest()
