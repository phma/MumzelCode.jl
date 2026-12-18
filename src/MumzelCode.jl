###########################################################################
#   Copyright (C) 2026 by Pierre Abbat                                    #
#   phma@bezitopo.org                                                     #
#   This file is part of Mumzel.                                          #
#                                                                         #
#   Mumzel is free software; you can redistribute it and/or modify        #
#   it under the terms of the GNU General Public License as published by  #
#   the Free Software Foundation; either version 3 of the License, or     #
#   (at your option) any later version.                                   #
#                                                                         #
#   Mumzel is distributed in the hope that it will be useful,             #
#   but WITHOUT ANY WARRANTY; without even the implied warranty of        #
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the         #
#   GNU General Public License for more details.                          #
#                                                                         #
#   You should have received a copy of the GNU General Public License     #
#   along with Mumzel; if not, see <http://www.gnu.org/licenses/>.        #
###########################################################################

module MumzelCode
include("TransLines.jl")
using .TransLines
using OffsetArrays,StaticArrays,Printf,FFTW,GLMakie,CairoMakie
export Codeword,permcode,permoct,cycleType,makeperms,makeperms2,permstr,outComb
export halfEncode,encode,encodeBytes,encodeSyncwords,codewordInt,intCodeword
export halfDecode,decode,appendCodeword!,decodeStream,outputTables
export TransLine,transmit!,Receiver,receiveBits!,Noisemaker,noise!
export testTransLine!,eyePattern,mumzelRunLengths
export mumzelIdleSpectrum,mumzelDataSpectrum
export nextCodeword,syncNoisyStream,probFalseSyncword

println("Mumzel Code © 2026 Pierre Abbat")
println("This program is free software; you can redistribute it and/or modify")
println("it under the terms of the GNU General Public License version 3 or later.")
println("Tables output by this program are in the public domain.")

const ENCODE_USING_TABLES=true
const DECODE_USING_TABLES=true
# These are for the multiplication and division tables. There are two, so that
# one can test encoding with tables against decoding with mul/div, or vice versa.

const letter=OffsetVector(
# 0101010 1010100 1010001 1000101 0010101 1100000 1000001 0000011
# 1100100 0110010 0011001 1010010 0110001 0110000 0100001 1000010
# 1001100 0100110 0010011 0100101 1000110 0011000 1000100 0010001
# 1101000 0110100 0011010 0001101 0101001 0001100 1001000 0100100
# 1011000 0101100 0010110 0001011 1001010 0000110 0010010 0001001
# 1000011 1100010 1001001 0100011 1100001 1010000 0010100 0000101
# 0000111 0001110 0011100 0111000 1110000 0101000 0100010 0001010
# Rows 0 to 6 consist of 5 numbers with 3 bits set and 3 numbers with 2 bits set,
# followed by their complements. The row number comes from the zel code, which
# is a base-7 code for 14 bits of the number (0-16383). The column comes from
# other parts of the number. Row 7 is not used for encoding; if it appears in
# decoding, the codeword is invalid or a framing error. A framing error of the
# idle codes appears as two adjacent row-0 codes opposite a row-7 code.
[
  0x2a,0x54,0x51,0x45,0x15, 0x60,0x41,0x03, 0x55,0x2b,0x2e,0x3a,0x6a, 0x1f,0x3e,0x7c,
  0x64,0x32,0x19,0x52,0x31, 0x30,0x21,0x42, 0x1b,0x4d,0x66,0x2d,0x4e, 0x4f,0x5e,0x3d,
  0x4c,0x26,0x13,0x25,0x46, 0x18,0x44,0x11, 0x33,0x59,0x6c,0x5a,0x39, 0x67,0x3b,0x6e,
  0x68,0x34,0x1a,0x0d,0x29, 0x0c,0x48,0x24, 0x17,0x4b,0x65,0x72,0x56, 0x73,0x37,0x5b,
  0x58,0x2c,0x16,0x0b,0x4a, 0x06,0x12,0x09, 0x27,0x53,0x69,0x74,0x35, 0x79,0x6d,0x76,
  0x43,0x62,0x49,0x23,0x61, 0x50,0x14,0x05, 0x3c,0x1d,0x36,0x5c,0x1e, 0x2f,0x6b,0x7a,
  0x07,0x0e,0x1c,0x38,0x70, 0x28,0x22,0x0a, 0x78,0x71,0x63,0x47,0x0f, 0x57,0x5d,0x75,
  0x01,0x02,0x04,0x08,0x10,0x20,0x40, 0x00, 0x7e,0x7d,0x7b,0x77,0x6f,0x5f,0x3f, 0x7f
],-1)

function invertLetter()
  inv=OffsetVector(fill(0xff,128),-1)
  for i in 0x00:0x7f
    inv[letter[i]]=i
  end
  inv
end

const invLetter=invertLetter()

# [1:5] are the letters, [6] is the sign bit
# The bytes can be the actual bit patterns of letters (0x00-0xff), indices of
# letters (0x00-0xff), permutations (0x0-0x4), or bit counts (0x2-0x5).
# Permutations are written in reverse order (43210 is the identity).
Codeword=SVector{6,UInt8}

const c43434=Codeword([4,3,4,3,4,0])
const c34343=Codeword([3,4,3,4,3,1])
const c33435=Codeword([5,3,4,3,3,0])
const c44342=Codeword([2,4,3,4,4,1])
const c43425=Codeword([5,2,4,3,4,0])
const c34352=Codeword([2,5,3,4,3,1])
const c33525=Codeword([5,2,5,3,3,0])
const c44252=Codeword([2,5,2,4,4,1])
const id=Codeword([0,1,2,3,4,5])

function codewordInt(c::Codeword)
  acc=UInt64(0)
  for i in 1:6
    acc|=UInt64(c[i])<<(7*(i-1))
  end
  acc
end

function intCodeword(int::Integer)
  @assert typemax(int)>=2^36
  cw=UInt8[]
  for i in 0:5
    push!(cw,(int>>(i*7))&0x7f)
  end
  cw[6]&=1
  Codeword(cw)
end

function appendCodeword!(stream::Vector{UInt8},cw::Codeword)
  int=codewordInt(cw)
  if length(stream)%3==0
    for i in 0:4
      push!(stream,(int>>(i*8))&0xff)
    end
  else
    stream[end]=stream[end]&0xf|((int&0xf)<<4)
    for i in 0:3
      push!(stream,(int>>(i*8+4))&0xff)
    end
  end
  stream
end

function appendCodeword!(stream::BitVector,cw::Codeword)
  int=codewordInt(cw)
  for i in 0:35
    push!(stream,int>>i&1)
  end
  stream
end

function extractCodeword(stream::Vector{UInt8},offset::Integer)
  int=zero(UInt64)
  byte=(offset>>3)+1
  bit=offset&7
  for i in 0:(4+(bit>4))
    int+=UInt64(stream[i+byte])<<(8*i)
  end
  int>>=bit
  intCodeword(int)
end

function extractCodeword(stream::BitVector,offset::Integer)
  int=zero(UInt64)
  for i in 0:35
    int+=UInt64(stream[i+offset+1])<<i
  end
  intCodeword(int)
end

function validOffset(stream::Vector{UInt8},offset::Integer)
  offset>=0 && offset+35<length(stream)*8
end

function validOffset(stream::BitVector,offset::Integer)
  offset>=0 && offset+35<length(stream)
end

"""
    const frameSyncTable

The `letterRows` values that occur next to the 7 when decoding
a framing error of syncwords.
"""
const frameSyncTable=
  [ 0x00, 0x01, 0x02, 0x03, 0x04, 0x32, 0x33, 0x34
  , 0x40, 0x42, 0x43, 0x44, 0x52, 0x53, 0x60, 0x61
  , 0x62, 0x63, 0x64
  ]

# Make the zel code table. Zel codes are 5-digit base-7 numbers.
# All data zel codes have at most two zeros and do not consist
# entirely of fives and sixes.
# Codes with four or five zeros are reserved for idle channel codes.
# Codes with a seven (which can't appear in a base-7 number) opposite two zeros,
# with the other two digits being anything but 7, are framing errors of the
# idle codes and are in the inverse zel table as 0x60nn, where nn is 25 (37)
# if the receiver should skip a bit and 23 (35) if it should repeat a bit.
# For *7*00, 0*7*0, and 00*7*, it sets the counter so that the next frame has
# the 7, which is at least 6 ones or 6 zeros in a row, centered on the parity
# bit.
function makezel()
  zel=OffsetVector(fill(0xffff,16384),-1)
  invZel=OffsetVector(fill(0xffff,32768),-1)
  n=0
  l=OffsetVector([0,0,0,0,0],-1)
  for i in 0:7^5-1
    r=i
    m=m2=0
    for j in 0:4
      l[j]=r%7
      r÷=7
      m+=l[j]==0
      m2+=l[j]>=5
    end
    if m<3 && m2<5
      r=0
      for j in 4:-1:0
	r=8*r+l[j]
      end
      invZel[r]=n
      zel[n]=r
      n+=1
    end
  end
  @assert n==16384
  for i in frameSyncTable
    word=0o00700+(i%16)<<9+(i÷16)<<3
    invZel[word]=0x6012
    word=(word<<3)&0o77770|(word>>12)&7
    invZel[word]=0x6019
    word=(word<<3)&0o77770|(word>>12)&7
    invZel[word]=0x6023
    word=(word<<3)&0o77770|(word>>12)&7
    invZel[word]=0x6025
    word=(word<<3)&0o77770|(word>>12)&7
    invZel[word]=0x602f
  end
  invZel[0]=0x7024 # bit 12 set means in sync
  zel,invZel
end

const zel,invZel=makezel()

function runLengths(bits::BitVector)
  behead=copy(bits)
  betail=copy(bits)
  if length(bits)>0
    popfirst!(behead)
    pop!(betail)
  end
  trans=behead.⊻betail
  pos=findall(trans)
  behead=copy(pos)
  betail=copy(pos)
  if length(pos)>0
    popfirst!(behead)
    pop!(betail)
  end
  behead.-betail
end

###########################################################################
#
# Permutations
#
# Permutations are written big-endian, e.g. 32104 is [4,0,1,2,3,0] (the sign bit
# in a Codeword is ignored).
#
###########################################################################

function permute(cword::Codeword,perm::Integer)
  mcword=MVector(cword)
  for i in 0:9
    if (perm>>i)&1==1
      mcword[i%5+1],mcword[(i+2)%5+1]=mcword[(i+2)%5+1],mcword[i%5+1]
    end
  end
  SVector(mcword)
end

"""
    permcode(cword::Codeword)

Given the number of 1-bits in each letter of a codeword, returns a 10-bit number
which can be looked up in a table to find how to undo the permutation and unpack
the bits. If a letter has <2 1-bits, returns a negative number. If a letter
has >5 ones, returns garbage.
"""
function permcode(cword::Codeword)
  pc=0
  for i in 1:5
    pc|=(cword[i]-2)<<(2*i-2)
  end
  pc
end

"""
    permoct(cword::Codeword)

Given a permutation of 0-4, returns a 15-bit number which can be printed in octal.
"""
function permoct(cword::Codeword)
  pc=0
  for i in 1:5
    pc|=UInt16(cword[i])<<(3*i-3)
  end
  pc
end

function permstr(perm::Integer)
  str=""
  sv=permute(Codeword([0,1,2,3,4,5]),perm)
  for i in 5:-1:1
    str*='0'+sv[i]
  end
  str
end

"""
    cycleType(cword::Codeword)

Given a permutation of 43210 (`cword[6]` is ignored), returns a `Codeword` in
which each byte in `[1:5]` is the cycle length of the byte in `cword`, except
if there are two 2-cycles, in which case one is distinguished as 6.
"""
function cycleType(cword::Codeword)
  cycle=[0,0,0,0,0,0]
  for i in 1:5
    if cycle[i]==0
      j=i
      k=0
      while (j!=i || k==0) && k<128
	j=cword[j]+1
	k+=1
      end
      if k==2
	for l in 1:5
	  if cycle[l]==k
	    k+=4
	  end
	end
      end
      j=i
      for l in 1:k
	cycle[j]=k
	j=cword[j]+1
      end
    end
  end
  Codeword(cycle)
end

function makeperms()
  ptable=OffsetVector(fill(0x0000,1024),-1)
  invPerm=OffsetVector(fill(0x0000,1024),-1)
  for i in 0x000:0x3ff
    a=permute(id,i)
    ptable[i]=permoct(a)
  end
  for j in 0x000:0x3ff
    for i in 0x000:0x3ff
      if ptable[i]==ptable[j] && count_ones(i)>=count_ones(j) && i!=j
	ptable[i]=j|32768
      end
    end
  end
  for i in 0x000:0x3ff
    if ptable[i]<32768
      a=permute(id,i)
      for j in 0x000:0x3ff
	if permute(a,j)==id
	  invPerm[j]=i
	end
      end
    end
  end
  (ptable,invPerm)
end

const (ptable,invPerm)=makeperms()

"""
    ptable::OffsetArray(::Vector{UInt16}, 0:1023)

Given the ten-bit code for a permutation, look up the 15-bit permoct code if it's
canonical, and another ten-bit code for the same permutation, with the high bit
set, if it isn't. Repeated lookup of codes with the high bit set will eventually
find the canonical code.
"""
ptable

"""
    invPerm::OffsetArray(::Vector{UInt16}, 0:1023)

Given the ten-bit code for a permutation, look up the ten-bit code for its
inverse. Looking up twice gets the canonical code for the original permutation.
"""
invPerm

"""
    octinx(oct::Integer)

Given the 15-bit octal code for a permutation, find its 10-bit code.
"""
function octinx(oct::Integer)
  for i in 0:1023
    if ptable[i]==oct
      return i
    end
  end
  return -1
end

function makeperms2()
  rot=0xdb # index of the permutation 04321, a rotation
  perm=OffsetMatrix(fill(0xfff,24,5),-1,-1)
  # There are 10 single swaps and 15 double swaps, 26 total involutions
  # including the identity. 5 of these are reflections. Of these, one is put
  # at perm[1,0] (0x039, 12340), and the others in perm[1,1:4]. That leaves
  # 22 involutions. The identity is put at perm[0,0], the multiplications by
  # 2 and 3 at perm[3,0] and perm[2,0] respectively, and the rest of the
  # involutions in perm[4:23,0]. All other permutations are computed by
  # rotating these 24.
  perm[:,0]=
  [ 0x000, 0x039, 0x0d0, 0x016
  , 0x04a, 0x001, 0x2d0, 0x006
  , 0x094, 0x002, 0x02d, 0x00c
  , 0x029, 0x004, 0x05a, 0x018
  , 0x052, 0x008, 0x0b4, 0x011
  , 0x025, 0x010, 0x168, 0x003
  ]
  for i in 0:23
    for j in 0:3
      perm[i,j+1]=octinx(permoct(permute(permute(id,perm[i,j]),rot)))
    end
  end
  perm
end

const perm=makeperms2()

"""
    outComb()

Output a table of the effects of permuting the four kinds of codewords.
"""
function outComb()
  for i in 0:119
    a=permoct(permute(id,perm[i%24,i÷24]))
    b=permoct(permute(c43434,perm[i%24,i÷24]))
    c=permoct(permute(c33435,perm[i%24,i÷24]))
    d=permoct(permute(c43425,perm[i%24,i÷24]))
    e=permoct(permute(c33525,perm[i%24,i÷24]))
    @printf "%3d %03x %05o %05o %05o %05o %05o\n" i perm[i%24,i÷24] a b c d e
  end
end

# Bits per letter, permutations thereof, and number of unpermuted words
# (not counting zel codes):
# 43434 10 5^5=3125	31250 125*250 100-16f 00-df 25088=112*224
# 33435 20 5^4*3=1875   37500 150*250 170-205 00-df 33600=150*224
# 43425 60 5^3*3^2=1125 67500 270*250 000-0ff 00-df 57344=256*224
# 33525 30 5^2*3^3=675  20250  81*250 000-205 e0-ff 16576=518*32=74*224
# Total		       156500 626*250
# Needed to encode 4 B 131072 (2^17; 14 bits are encoded by zel, 1 bit is encoded by flipping)
#
# Alternating group (60 members, starred are used for 33525):
# *43210 *04321 *10432 *21043 *32104
# *34120 *03412 *20341 *12034 *41203
# *02314 *40231 *14023 *31402 *23140
# *34201 *13420 *01342 *20134 *42013
# *03124 *40312 *24031 *12403 *31240
# *42301 *14230 *01423 *30142 *23014
#  10324  41032  24103  32410  03241
#  42130  04213  30421  13042  21304
#  10243  31024  43102  24310  02431
#  41320  04132  20413  32041  13204
#  02143  30214  43021  14302  21430
#  01234  40123  34012  23401  12340
# 2^nx+b group (20 members, starred are used for 43434):
# *43210 *04321 *10432 *21043 *32104
# *31420 *03142 *20314 *42031 *14203
#  12340  01234  40123  34012  23401
#  24130  02413  30241  13024  41302

const perm60=OffsetVector(
  [ 0x000, 0x0db, 0x055, 0x249, 0x03f
  , 0x2d0, 0x005, 0x09a, 0x074, 0x048
  , 0x02d, 0x00a, 0x059, 0x017, 0x090
  , 0x05a, 0x014, 0x093, 0x02e, 0x009
  , 0x0b4, 0x028, 0x126, 0x01d, 0x012
  , 0x168, 0x050, 0x04d, 0x03a, 0x024
  , 0x03c, 0x003, 0x0d8, 0x056, 0x24a
  , 0x02b, 0x125, 0x01e, 0x011, 0x06c
  , 0x018, 0x036, 0x06a, 0x0d2, 0x00f
  , 0x069, 0x0d1, 0x00c, 0x01b, 0x035
  , 0x099, 0x0ac, 0x04b, 0x078, 0x006
  , 0x027, 0x09c, 0x053, 0x04e, 0x039
  ],-1)

const perm20=OffsetVector(
  [ 0x000, 0x0db, 0x055, 0x249, 0x03f
  , 0x016, 0x091, 0x02c, 0x00b, 0x058
  , 0x039, 0x027, 0x09c, 0x053, 0x04e
  , 0x0d0, 0x00d, 0x01a, 0x034, 0x068
  ],-1)

const invPerm60=map(x->invPerm[x],perm60)
const invPerm20=map(x->invPerm[x],perm20)

function makeLetterPerm()
  letterPerm=OffsetVector(fill(0xff,1024),-1)
  for (i,c) in pairs(perm20[0:9])
    p=permute(c43434,c)
    letterPerm[permcode(p)]=i-1 # slicing an OffsetVector removes the offset
    letterPerm[1023-permcode(p)]=i-1
  end
  for (i,c) in pairs(perm20)
    p=permute(c33435,c)
    letterPerm[permcode(p)]=i+64
    letterPerm[1023-permcode(p)]=i+64
  end
  for (i,c) in pairs(perm60)
    p=permute(c43425,c)
    letterPerm[permcode(p)]=i+128
    letterPerm[1023-permcode(p)]=i+128
  end
  for (i,c) in pairs(perm60[0:29])
    p=permute(c33525,c)
    letterPerm[permcode(p)]=i+191
    letterPerm[1023-permcode(p)]=i+191
  end
  letterPerm
end

function perm60Inverses()
  for i in 0:59
    for j in 0:59
      if permute(permute(id,perm60[i]),perm60[j])==id
	print('*')
      else
	print(' ')
      end
    end
    println()
  end
end

function perm20Inverses()
  for i in 0:19
    for j in 0:19
      if permute(permute(id,perm20[i]),perm20[j])==id
	print('*')
      else
	print(' ')
      end
    end
    println()
  end
end

"""
    letterPerm::OffsetVector{UInt8}

Given the number returned by `permcode` (0-1023), returns an index to `perm20`
or `perm60`. The maximum valid value is 0xdd, so if the top three bits are all 1,
the permcode is invalid.
"""
const letterPerm=makeLetterPerm()

###########################################################################
#
# Frequency spectrum
#
###########################################################################

const spectrumBytes=457524
# This makes 4117716 bits of Mumzel code. 4117715 is a 7-smooth odd number.

function window(buf::BitVector)
# This is a von Hann window (sometimes erroneously called Hanning by confusion
# with the Hamming window, which is slightly raised to cancel a sidelobe).
# The hanning function in DSP.jl is not suitable for this use because it reaches
# 0 at the end samples, not half a sample beyond them.
  sz=length(buf)
  ret=fill(0.0,sz)
  for i in eachindex(buf)
    ret[i]=(buf[i]*2-1)*(1-cos((2*i-1)*π/sz))
  end
  ret
end

"""
    spectrum(data::Vector{<:Real})

Computes a smoothed frequency spectrum of `data`. `length(data)` must be odd and
should be 7-smooth. Returns `(freqs,amps)` which are frequencies and RMS
amplitudes.
"""
function spectrum(data::Vector{<:Real})
  rawSpectrum=OffsetVector(fftshift(FFTW.r2r(data,FFTW.DHT)),-length(data)÷2-1)
  imax=length(data)÷2
  freqs=Int[]
  amps=Float64[]
  for i in 0:floor(Int,√imax)
    push!(freqs,i*i)
  end
  if freqs[end]<imax
    push!(freqs,imax)
  end
  for i in eachindex(freqs)
    lo=-1
    hi=imax+1
    if i>1
      lo=freqs[i-1]
    end
    if i<length(freqs)
      hi=freqs[i+1]
    end
    mid=freqs[i]
    sumWeights=weightedSum=0.0
    for j in lo+1:hi-1
      weight=0
      if j<mid
	weight=(lo-j)/(lo-mid)
      else
	weight=(hi-j)/(hi-mid)
      end
      sumWeights+=weight
      weightedSum+=weight*(rawSpectrum[j]^2+rawSpectrum[-j]^2)
    end
    push!(amps,√(weightedSum/sumWeights))
  end
  freqs,amps
end

###########################################################################
#
# Graphing
#
###########################################################################

function graph(data::Vector{<:Real})
  g=Figure()
  gax=Axis(g[1,1])
  lines!(gax,data)
  display(g)
end

function eyePattern(data::Vector{<:Real})
  ey=Figure()
  eyax=Axis(ey[1,1])
  for i in 1:8:length(data)-16
    lines!(eyax,data[i:i+16])
  end
  display(ey)
end

function runLengthHisto(data::BitVector)
  rl=Figure()
  rlax=Axis(rl[1,1])
  rldata=runLengths(data)
  hist!(rlax,rldata,bins=-0.5:maximum(rldata)+.5,bar_labels=:values)
  display(rl)
end

function plotSpectrum(freqs::Vector{<:Real},amps::Vector{<:Real})
  sp=Figure()
  spax=Axis(sp[1,1])
  lines!(spax,freqs,amps)
  display(sp)
end

function mumzelRunLengths()
  GLMakie.activate!
  sent=pncode(2^20)
  encoded=encodeBytes(sent)
  runLengthHisto(encoded)
end

function mumzelIdleSpectrum()
  GLMakie.activate!
  encoded=encodeSyncwords(spectrumBytes÷4)
  pop!(encoded)
  freqs,amps=spectrum(window(encoded))
  plotSpectrum(freqs,amps)
end

function mumzelDataSpectrum()
  GLMakie.activate!
  sent=pncode(spectrumBytes)
  encoded=encodeBytes(sent,false)
  pop!(encoded)
  freqs,amps=spectrum(window(encoded))
  plotSpectrum(freqs,amps)
end

###########################################################################
#
# Encoding
#
###########################################################################

function makeEncodeTable43434()
  # This table is used for encoding part B of all patterns as well as part A
  # of pattern 43434.
  table=OffsetVector(fill(0x0000,250),-1)
  for i in 0:249
    table[i]=(i÷25)<<6|(i÷5%5)<<3|(i%5)
  end
  table
end

const encodeTable43434=makeEncodeTable43434()

function makeEncodeTable33435()
  table=OffsetVector(fill(0x0000,150),-1)
  for i in 0:149
    table[i]=(i÷75)<<8|(i÷15%5)<<5|(i÷3%5)<<2|(i%3+1)
  end
  table
end

const encodeTable33435=makeEncodeTable33435()

function makeEncodeTable43425()
  table=OffsetVector(fill(0x0000,270),-1)
  for i in 0:269
    table[i]=(i÷45)<<7|(i÷9%5)<<4|(i÷3%3+1)<<2|(i%3+1)
  end
  table
end

const encodeTable43425=makeEncodeTable43425()

function makeEncodeTable33525()
  table=OffsetVector(fill(0x00,81),-1)
  for i in 0:80
    table[i]=(i÷27)<<6|(i÷9%3+1)<<4|(i÷3%3+1)<<2|(i%3+1)
    # The high trit does not get 1 added because it goes to the permutation,
    # not to a letter.
  end
  table
end

const encodeTable33525=makeEncodeTable33525()

function makeDivide7Table()
  table=OffsetVector(fill(0x0000,0x206),-1)
  for i in 0:0x205
    table[i]=(i÷7)<<3|(i%7)
  end
  table
end

const divide7Table=makeDivide7Table()

function halfEncode(sign::Integer,partA::Integer,partB::Integer,zelPart::Integer)
  # partA ranges from 0 to 625 and selects the kind of letters and permutations
  # and the 5 or 3 of the last three letters before permutation.
  # partB ranges from 0 to 249 and selects the 5 of the first two letters
  # and the 10 of the permutation.
  # zelPart ranges from 0 to 16384 and selects the 7 of all five letters.
  # If zelPart=16384, that means the 7s are all 0, i.e. an idle code.
  # sign inverts all the bits.
  #
  # The idle codes are half-encoded as follows:
  # Idle code 0 (which ends with 0) is 111111000101010101010101010101100000.
  # Sign bit=1
  # 0000011 1010101 0101010 1010101 0011111
  # 2-2-0 4-0-0 3-0-0 4-0-0 5-0-0
  # 00000 is not a valid zel code (all 0s is used only for idle).
  # 24345 is the 59th permutation (of 0-59, 12340) of 43425. Undoing the
  # permutation gives 4-0-0 3-0-0 4-0-0 2-2-0 5-0-0.
  # So partA=506 (last of the 6 groups of 45, plus 6 to get 020), partB=225
  # (the 9 of 59, times 25), and zelPart=16384.
  # Idle code 1 is 000000110101010101010101010110011111.
  # Sign bit=0
  # 0000011 0101010 1010101 0101011 0011111
  # 2-2-0 3-0-0 4-0-0 4-1-0 5-0-0
  # 23445 is the 16th permutation (of 0-59, 13420) of 43425. Undoing the
  # permutation gives 4-0-0 3-0-0 4-1-0 2-2-0 5-0-0.
  # So partA=335 (group 1 starts at 320, plus 15 to get 120), partB=150
  # (the 6 of 16, times 25), and zelPart=16384.
  perminx=permtype=0
  zelCode=0x0000
  cw=[0,0,0,0,0,0]
  @assert partA<=625
  if partA<125
    perminx=0
    permtype=10 # pattern 43434
    cw[5]=8 # selects 4 bits set letters
    cw[4]=0 # selects 3 bits set letters
    if ENCODE_USING_TABLES
      b=encodeTable43434[partA]
      cw[3]=8+b>>6
      cw[2]=0+(b>>3)&7
      cw[1]=8+b&7
    else
      cw[3]=8+partA÷25
      cw[2]=0+(partA÷5)%5
      cw[1]=8+partA%5
    end
  elseif partA<275
    partA-=125
    permtype=20 # pattern 33435
    cw[5]=0
    cw[4]=0
    if ENCODE_USING_TABLES
      b=encodeTable33435[partA]
      perminx=Int(b>>8)
      cw[3]=8+(b>>5)&7
      cw[2]=0+(b>>2)&7
      cw[1]=12+b&3
    else
      perminx=partA÷75
      partA%=75
      cw[3]=8+partA÷15
      cw[2]=0+(partA÷3)%5
      cw[1]=13+partA%3 # 13 selects 5 bits set letters, of which there are 3 columns
    end
  elseif partA<545
    partA-=275
    permtype=60 # pattern 43425
    cw[5]=8
    cw[4]=0
    if ENCODE_USING_TABLES
      b=encodeTable43425[partA]
      perminx=Int(b>>7)
      cw[3]=8+(b>>4)&7
      cw[2]=4+(b>>2)&3
      cw[1]=12+b&3
    else
      perminx=partA÷45
      partA%=45
      cw[3]=8+partA÷9
      cw[2]=5+(partA÷3)%3 # 5 selects 2 bits set letters
      cw[1]=13+partA%3
    end
  else
    partA-=545
    permtype=30 # pattern 33525
    cw[5]=0
    cw[4]=0
    if ENCODE_USING_TABLES
      b=encodeTable33525[partA]
      perminx=Int(b>>6)
      cw[3]=12+(b>>4)&3
      cw[2]=4+(b>>2)&3
      cw[1]=12+b&3
    else
      perminx=partA÷27
      partA%=27
      cw[3]=13+partA÷9
      cw[2]=5+(partA÷3)%3
      cw[1]=13+partA%3
    end
  end
  if ENCODE_USING_TABLES
    b=encodeTable43434[partB]
    perminx=perminx*10+b>>6
    cw[5]+=(b>>3)&7
    cw[4]+=b&7
  else
    perminx=perminx*10+partB÷25
    cw[5]+=(partB÷5)%5
    cw[4]+=partB%5
  end
  if zelPart>=0 && zelPart<16384
    zelCode=zel[zelPart]
  else
    zelCode=0x0000
  end
  for i in 0:4
    cw[i+1]+=((zelCode>>(3*i))&7)<<4
    cw[i+1]=letter[cw[i+1]]⊻(sign*127)
  end
  cw[6]=sign
  cw=Codeword(cw)
  if permtype&(permtype>>1)>0 # in hardware, it is sufficient to and bits 2 and 3
    cw=permute(cw,perm60[perminx])
  else
    cw=permute(cw,perm20[perminx])
  end
  cw
end

function encode(n::Unsigned,bits::Integer)
  # Encodes the following plaintexts:
  # n		bits
  # 32-bit int	32
  # Control	25 (TBD)
  # 24-bit int	24
  # 16-bit int	16
  # 8-bit int	8
  # 0 to 1-127	1-7
  # 0 or 1	0 (idle code)
  # Control codes range from 0x0000000 to 0x0ffffff, which could be used in
  # pairs for MAC addresses, then 0x1000000 to 0x177ffff with sign bit 1, then
  # 0x1780000 to 0x1eefe01; the code for 0x1eefe02 would be the same as for
  # a single one-bit.
  zelPart=Int(n&0x03fff)
  mumPart=Int((n&0x7fffffff)>>14)
  signBit=Int(n>>31);
  partA=626
  partB=250
  if bits==32
    if signBit!=0
      zelPart⊻=0x3fff	# flipping all bits of the input
      mumPart⊻=0x1ffff	# flips all bits of the output
    end
  elseif bits==25
    if n>0x177ffff
      signBit=0
      ninv=0x2efffff-n
      zelPart=Int(ninv&0x03fff)
      mumPart=Int((ninv&0x7fffffff)>>14)+0x20000
      if n>0x1eefe01
	mumPart=262144
      end
    else
      signBit=1
      mumPart+=0x20000
    end
  elseif bits==24
    mumPart+=0x20000
  elseif bits==16
    mumPart+=0x20400
  elseif bits==8
    mumPart+=0x20404
  elseif bits==7
    mumPart+=0x20404
    zelPart+=0x100
  elseif bits==6
    mumPart+=0x20404
    zelPart+=0x180
  elseif bits==5
    mumPart+=0x20404
    zelPart+=0x1c0
  elseif bits==4
    mumPart+=0x20404
    zelPart+=0x1e0
  elseif bits==3
    mumPart+=0x20404
    zelPart+=0x1f0
  elseif bits==2
    mumPart+=0x20404
    zelPart+=0x1f8
  elseif bits==1
    mumPart+=0x20404
    zelPart+=0x1fc
  elseif bits==0
    mumPart=156500
  else
    mumPart=262144
  end
  if bits>0 && n>>bits>0
    mumPart=262144
  end
  if mumPart==262144
    throw(DomainError((n,bits),"encode: Too many bits, or the number of bits is invalid."))
  end
  if mumPart<156500
    if mumPart&255<224
      if mumPart>>8<256
	partA=(mumPart>>8)+275
      elseif mumPart>>8<0x170
	partA=(mumPart>>8)-256
      else
	partA=(mumPart>>8)+125-0x170
	@assert partA<545
      end
      partB=mumPart&0xff
    else
      if ENCODE_USING_TABLES
	b=divide7Table[mumPart>>8]
	partA=(b>>3)+545
	partB=(b&7)*32+(mumPart&31)
      else
	partA=(mumPart>>8)÷7+545
	partB=((mumPart>>8)%7)*32+(mumPart&31)
      end
      @assert partA<626
    end
  else
    if isodd(n)
      partA=335
      partB=150
      signBit=0
    else
      partA=506
      partB=225
      signBit=1
    end
    zelPart=16384
  end
  halfEncode(signBit,partA,partB,zelPart)
end

function encodeBytes(bytes::Vector{UInt8},syncs::Bool=true)
  stream=BitVector([])
  for i in 1:(5*syncs) # It takes 8 syncwords to synchronize and 1 more to flip.
    appendCodeword!(stream,encode(0x1,0))
    appendCodeword!(stream,encode(0x0,0))
  end
  for i in 1:4:length(bytes)
    nbits=8*min(4,length(bytes)-i+1)
    word=0x00000
    for j in 0:8:nbits-1
      word+=UInt32(bytes[i+j÷8])<<j
    end
    appendCodeword!(stream,encode(word,nbits))
  end
  if syncs
    appendCodeword!(stream,encode(0x1,0))
    appendCodeword!(stream,encode(0x0,0))
  end
  stream
end

function encodeSyncwords(nsyncs::Integer)
  stream=BitVector([])
  for i in 1:nsyncs
    appendCodeword!(stream,encode(UInt8(i&1),0))
  end
  stream
end

###########################################################################
#
# Decoding
#
###########################################################################

function makeDivide10Table()
  table=OffsetVector(fill(0x00,64),-1)
  for i in 0:63
    table[i]=(i÷10)<<4|(i%10)
  end
  table
end

const divide10Table=makeDivide10Table()

function letterRowsIdle(cw::Codeword)
  # for figuring out how to distinguish data zapped with noise pulses
  # from framing errors of syncwords
  map(x->invLetter[x],cw)
end

function halfDecode(cw::Codeword)
  pc=permcode(map(UInt8∘count_ones,cw))
  pc=min(max(pc,0),1023)
  perminx=letterPerm[pc]
  letterRows=map(x->invLetter[x]>>4,cw)
  noPermute=perminx>0xdf || findfirst(x->x==7,letterRows)<6 # the sign bit turns into 7
  if noPermute
    cwup=cw
  else
    if perminx<0x80
      cwup=permute(cw,invPerm20[perminx&0x3f])
    else
      cwup=permute(cw,invPerm60[perminx&0x3f])
    end
  end
  letterRows=map(x->invLetter[x]>>4,cwup)
  letterColumns=map(x->invLetter[x]&0xf,cwup)
  zelPart=invZel[permoct(letterRows)]
  if DECODE_USING_TABLES
    b=divide10Table[perminx&63]
    perminxA=b>>4
    perminxB=b&15
  else
    perminxA=(perminx&63)÷10
    perminxB=(perminx&63)%10
  end
  partB=perminxB*25+(letterColumns[5]&7)*5+(letterColumns[4]&7)
  # partB ranges from 0 to 249, but only 0-223 is valid,
  # except syncword 1, which is 225.
  if perminx<64 # pattern 43434
    partA=(letterColumns[3]&7)*25+(letterColumns[2]&7)*5+(letterColumns[1]&7)
  elseif perminx<128 # pattern 33435
    partA=(letterColumns[3]&7)*15+(letterColumns[2]&7)*3+(letterColumns[1]&7-5)+125
    partA+=perminxA*75
  elseif perminx<192 # pattern 43425
    partA=(letterColumns[3]&7)*9+(letterColumns[2]&7-5)*3+(letterColumns[1]&7-5)+275
    partA+=perminxA*45
  else # pattern 33525
    partA=(letterColumns[3]&7-5)*9+(letterColumns[2]&7-5)*3+(letterColumns[1]&7-5)+545
    partA+=perminxA*27
  end
  signBit=cw[6]
  if zelPart<0x4000 && sum(map(count_ones,cw))!=18
    zelPart=0xffff
  end
  if zelPart&0x6000==0x6000
    # Check that the letters opposite the one in row 7 (at least 6 ones or zeros)
    # are alternating zeros and ones (in column 0 or 8, they're already known
    # to be in row 0).
    if zelPart&0xff==0x12 && (letterColumns[1]&7>0 || letterColumns[5]&7>1)
      zelPart=0xffff
    end
    if zelPart&0xff==0x19 && (letterColumns[2]&7>0 || letterColumns[1]&7>0)
      zelPart=0xffff
    end
    if zelPart&0xff==0x23 && (letterColumns[3]&7>0 || letterColumns[2]&7>0)
      zelPart=0xffff
    end
    if zelPart&0xff==0x25 && (letterColumns[4]&7>0 || letterColumns[3]&7>1)
      zelPart=0xffff # letterColumns[3] can be 0x54
    end
    if zelPart&0xff==0x2f && (letterColumns[5]&7>0 || letterColumns[4]&7>1)
      zelPart=0xffff
    end
  end
  (signBit,partA,partB,zelPart)
end

"""
    decode(cw::Codeword,flip::Bool)

Decodes a `Codeword`. The return value is `(n,bits,codeBits,upsideDown)` where

- `bits`==0: it's a syncword or framing error thereof
- `bits`∈[1,32]\\25: `n` is data
- `bits`==25: `n` is a control code
- `bits`<0: it's an error.

`codeBits` is the number of bits till the next frame (normally 36); `upsideDown` should be xored into the next `flip`.
"""
function decode(cw::Codeword,flip::Bool)
  if flip
    cw=Codeword([cw[1]⊻0x7f,cw[2]⊻0x7f,cw[3]⊻0x7f,cw[4]⊻0x7f,cw[5]⊻0x7f,cw[6]⊻0x1])
  end
  (signBit,partA,partB,zelPart)=halfDecode(cw)
  codeBits=36 # wait 36 bits for next frame, unless it's a framing error
  n=0
  upsideDown=((partA==335 && partB==150 && signBit==1) ||
	      (partA==506 && partB==225 && signBit==0)) && zelPart==0x7024
  # Possible errors:
  # Code is not bit-balanced
  # Zel code invalid
  # Bit count of any letter is 0, 1, 6, or 7, except framing error
  # Bit count pattern is 42525
  # Part A is out of range for the bit count pattern
  # Part B is more than 223, except syncword
  if zelPart==0xffff # it's undecodable
    bits=-1
  elseif zelPart>0x6000 # idle code, syncword (including framing error)
    bits=0
    codeBits=Int(zelPart&0xff)
    if partA==335 && partB==150
      n=1
    elseif partA==506 && partB==225
      n=0
    elseif zelPart==0x7024
      bits=-1 # in sync, but neither valid syncword
    else
      n=65535 # framing error
    end
  else
    if partA<545
      if partA<125		# pattern 43434
	mumPart=partA+0x100
	if mumPart>0x16f
	  mumPart=-1
	end
      elseif partA<275		# pattern 33435
	mumPart=partA-125+0x170 # all 150 rows are used, no check needed
      else			# pattern 43425
	mumPart=partA-275
	if mumPart>255
	  mumPart=-1
	end
      end
      mumPart=mumPart*256+partB
    else			# pattern 33525
      mumPart=((partA-545)*7+(partB>>5))<<8+(partB&31)+0xe0
      if partA-545>73
	mumPart=-1
      end
    end
    n=mumPart<<14+zelPart
    if n>=0x80000000
      n-=0x80000000
      if iseven(signBit) && n>0x10101fd
	n=0x2efffff-n
	signBit=0x1
      end
      if isodd(signBit)
	bits=25
      elseif n>=0x10101fc
	n-=0x10101fc
	bits=1
      elseif n>=0x10101f8
	n-=0x10101f8
	bits=2
      elseif n>=0x10101f0
	n-=0x10101f0
	bits=3
      elseif n>=0x10101e0
	n-=0x10101e0
	bits=4
      elseif n>=0x10101c0
	n-=0x10101c0
	bits=5
      elseif n>=0x1010180
	n-=0x1010180
	bits=6
      elseif n>=0x1010100
	n-=0x1010100
	bits=7
      elseif n>=0x1010000
	n-=0x1010000
	bits=8
      elseif n>=0x1000000
	n-=0x1000000
	bits=16
      else
	bits=24
      end
    else
      if isodd(signBit)
	n⊻=0xffffffff
      end
      bits=32
    end
  end
  if (partB>223 && bits>0) || n<0
    bits=-1
  end
  (n,bits,codeBits,upsideDown)
end

function decodeStream1(stream,offset::Integer,flip::Bool)
  decode(extractCodeword(stream,offset),flip)
end

"""
    decodeStream(stream,offset::Integer,flip::Bool)

Decode `stream`, which can be a `BitVector` or a `Vector{UInt8}`, into a
`Vector{Tuple{Int,Int,Int,Bool}}`. For the meaning of the `Tuple`, see `decode`.
"""
function decodeStream(stream,offset::Integer,flip::Bool)
  i=0
  ret=Tuple{Int,Int,Int,Bool}[]
  while validOffset(stream,offset)
    dec=decodeStream1(stream,offset,flip)
    if i>0 || dec[2]>=0
      push!(ret,dec)
    end
    i+=1
    offset+=ret[end][3]
    flip⊻=ret[end][4]
  end
  ret
end

"""
    decodeSync(stream,flip::Bool)

Decode `stream`, which can be a `BitVector` or a `Vector{UInt8}`, into a
`Vector{Tuple{Int,Int,Int,Bool}}`, always advancing 36 bits even on framing
errors of syncwords. For the meaning of the `Tuple`, see `decode`.
"""
function decodeSync(stream,flip::Bool)
  offset=0
  ret=Tuple{Int,Int,Int,Bool}[]
  while validOffset(stream,offset)
    push!(ret,decodeStream1(stream,offset,flip))
    offset+=36
  end
  ret
end

"""
    tuplesBytes(tuples::Vector{Tuple{Int,Int,Int,Bool}})

Convert a vector of tuples to a vector of bytes, assuming that the original
was a vector of bytes, and a vector of errors. The first member of a tuple is
the bytes, the second is the number of bits, and the other two are ignored.
The numbers of bits are handled as follows:

- -1: it's an error. Push four bytes and an error range.
- 0: it's a syncword or framing error of a syncword. Do nothing.
- 1-7: it's a partial byte, which violates the assumption. Treat as an error.
- 8, 16, 24, 32: it's data. Push 1, 2, 3, or 4 bytes of the first `Int`.
- 25: it's a control word. Treat as an error.
"""
function tuplesBytes(tuples::Vector{Tuple{Int,Int,Int,Bool}})
  bytes=UInt8[]
  errors=UnitRange{Int}[]
  for tup in tuples
    if tup[2]==0
      # syncword, do nothing
    elseif tup[2]<8 || tup[2]==25
      push!(errors,length(bytes)+1:length(bytes)+4)
      for i in 1:4
	push!(bytes,i)
      end
    else
      for i in 0:8:tup[2]-1
	push!(bytes,(tup[1]>>i)&0xff)
      end
    end
  end
  bytes,errors
end

function decodeBytes(stream,offset::Integer,flip::Bool)
  tuplesBytes(decodeStream(stream,offset,flip))
end

###########################################################################
#
# Testing with transmission line
#
###########################################################################

function lfsr1(n::Integer)
  ((n&1)*0x84802140)⊻(n>>1)
end

const lfsr=OffsetArray(map(collect(0:255)) do x
  for i in 1:8
    x=lfsr1(x)
  end
  convert(UInt32,x)
end,0:255)

function pncode(len)
  acc=0xdeadc0de
  vec=fill(0x00,len)
  @inbounds for i in eachindex(vec)
    acc=(acc>>8)⊻lfsr[acc&255]⊻vec[i]
    vec[i]=acc&255
  end
  vec
end

function countErrors(sent::Vector{UInt8},
		     received::Vector{UInt8},
		     errors::Vector{UnitRange{Int}})
  j=1
  errorCount=0
  erasureCount=0
  rightErasureCount=0 # byte was received right, but called an error
  for i in eachindex(sent)
    if j<=length(errors) && i>errors[j].stop
      j+=1
    end
    wrng=i>length(received) || sent[i]!=received[i]
    eras=j<=length(errors) && i∈errors[j]
    errorCount+=wrng&!eras
    erasureCount+=eras
    rightErasureCount+=eras&!wrng
  end
  (errorCount,erasureCount,rightErasureCount)
end

function testTransLine!(tl::TransLine,rcv::Receiver)
  GLMakie.activate!
  sent=pncode(2^20)
  encoded=encodeBytes(sent)
  signal=transmit!(tl,encoded)
  #graph(signal[1:8*360])
  rbits=receiveBits!(rcv,signal)
  graph(rcvdbg[1:8*360])
  received,errors=decodeBytes(rbits,0,false)
  countErrors(sent,received,errors)
end

###########################################################################
#
# Measure probability of false syncword
#
###########################################################################

acc::UInt32=0x0
const numTrials=1048576

function nextWord()
  global acc
  acc+=0x9e3779b9
end

function nextCodeword()
  encode(nextWord(),32)
end

function syncNoisyStream(pulseLength::Integer)
  r=0x00000
  i=0
  pos=1
  stream=BitVector([])
  while i<numTrials
    if i%32==0
      r=rand(rng,UInt32)
    end
    while pos+pulseLength>length(stream)
      appendCodeword!(stream,nextCodeword())
    end
    for j in 0:pulseLength-1
      stream[pos+j]=i&1
    end
    pos+=pulseLength+37+(r>>(i%32))&1
    i+=1
  end
  stream
end

function probFalseSyncword(pulseLength::Integer)
  decoded=decodeSync(syncNoisyStream(pulseLength),false)
  count(x->x[2]==0,decoded)/numTrials
end

function probFalseSyncword()
  for pl in 1:36
    @printf "%2d %10.8f\n" pl probFalseSyncword(pl)
  end
end

###########################################################################
#
# Table output
#
###########################################################################

function outTableVerilog(tableName::String,table::OffsetVector{<:Integer},width::Integer)
  file=open(tableName*".v","w")
  indexTopBit=ceil(Int,log2(length(table)))-1
  @printf file "reg [%d:0] %s[%d:0];\n" width-1 tableName indexTopBit
  hexWid=cld(width,4)
  fmt=Printf.Format(@sprintf "%%s[%%d]=%%d'h%%0%dx;\n" hexWid)
  for i in eachindex(table)
    @assert (1<<width)&table[i]==0
    Printf.format(file,fmt,tableName,i,width,table[i])
  end
  close(file)
end

function outputTables()
  outTableVerilog("letter",letter,7)
  outTableVerilog("invLetter",invLetter,7)
  outTableVerilog("zel",zel,15)
  outTableVerilog("invZel",invZel,16)
  outTableVerilog("perm60",perm60,10)
  outTableVerilog("invPerm60",invPerm60,10)
  outTableVerilog("perm20",perm20,10)
  outTableVerilog("invPerm20",invPerm20,10)
  outTableVerilog("letterPerm",letterPerm,8)
  outTableVerilog("encodeTable43434",encodeTable43434,10)
  outTableVerilog("encodeTable33435",encodeTable33435,9)
  outTableVerilog("encodeTable43425",encodeTable43425,10)
  outTableVerilog("encodeTable33525",encodeTable33525,8)
  outTableVerilog("divide7Table",divide7Table,10)
  outTableVerilog("divide10Table",divide10Table,8)
end

end # module MumzelCode
