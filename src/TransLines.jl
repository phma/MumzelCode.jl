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

module TransLines
# Simulates a transmission line
using OffsetArrays,Random
export TransLine,transmit!,Receiver,receiveBits!
export Noisemaker,noise!,rng,rcvdbg

fastRate::Float64=0.2
slowRate::Float64=1/8/1331

rng=RandomDevice()

mutable struct Noisemaker
  next	::Int
  int	::Int
  Noisemaker()=new(0,0)
end

const fibo::OffsetVector{Int16}=OffsetVector(
  [13,21,34,55,89,144,233,377,610,987,1597,2584,4181,6765,10946,17711]
  ,-1) # start with 13 because 8 is a power of 2

function delay(n::Integer)
  2^(n÷16+4)+fibo[n%16]
end

function noise!(nm::Noisemaker)
  nm.next-=1
  if nm.next<0
    nm.next+=delay(rand(rng,UInt8))
    nm.int=rand(rng,UInt8)
  end
  if nm.next<2
    real((7im/8-1/2)^(nm.int+nm.next))*64
  else
    0.0
  end
end

mutable struct TransLine
  fast		::Float64
  slow		::Float64
  noiseAmp	::Float64
  nm		::Noisemaker
  TransLine()=new(0,0,1,Noisemaker())
  TransLine(amp::Real)=new(0,0,amp,Noisemaker())
end

# unrelated to Base.filter!
function filter!(tl::TransLine,sample::AbstractFloat)
  tl.fast=tl.fast*(1-fastRate)+sample*fastRate
  tl.slow=tl.slow*(1-slowRate)+sample*slowRate
  tl.fast-tl.slow
end

"""
    transmit!(tl::TransLine,stream::Vector{UInt8}[,nbits::Integer])

`stream` is little-endian and is a stream of codewords consisting of bits.
Returns a stream of `Int8` samples, eight samples per bit. If `nbits` is not
specified, it is the number of bits in `stream`.
"""
function transmit!(tl::TransLine,stream::Vector{UInt8},nbits::Integer)
  ret=Int16[]
  for i in 8:nbits+7
    b=Float64((stream[i÷8]>>(i%8))&1)*2-1
    for j in 1:8
      sample=filter!(tl,b)
      push!(ret,floor(sample*128+tl.noiseAmp*noise!(tl.nm)))
    end
  end
  ret
end

function transmit!(tl::TransLine,stream::BitVector)
  ret=Int16[]
  for i in 1:length(stream)
    b=Float64(stream[i])*2-1
    for j in 1:8
      sample=filter!(tl,b)
      push!(ret,floor(sample*128+tl.noiseAmp*noise!(tl.nm)))
    end
  end
  ret
end

function transmit!(tl::TransLine,stream::Vector{UInt8})
  transmit!(tl,stream,length(stream)*8)
end

recvRate::Float64=1/8/16

mutable struct Receiver
  avg	::Float64
  buf	::Vector{Float64}
  phase	::Int
  pherr	::Int
  Receiver()=new(0,Float64[],16,0)
end

const rcvdbg=Float64[]

function receiveBits!(rcv::Receiver,stream::Vector{<:Integer})
  ret=BitVector([])
  empty!(rcvdbg)
  for sample in stream
    sample+=0.5
    push!(rcv.buf,sample-rcv.avg)
    push!(rcvdbg,sample-rcv.avg)
    rcv.avg=sample*recvRate+rcv.avg*(1-recvRate)
    if length(rcv.buf)>16
      popfirst!(rcv.buf)
    end
    rcv.phase-=1
    if rcv.phase==0
      push!(ret,rcv.buf[3]+rcv.buf[5]+rcv.buf[7]>0)
      # TODO should it convert the three samples to bits and vote?
      if rcv.buf[8]*rcv.buf[10]<0
	rcv.pherr+=(rcv.buf[8]*rcv.buf[9]<0) ? 1 : -1
      end
      if rcv.buf[7]*rcv.buf[3]<0
	rcv.pherr+=(rcv.buf[7]*rcv.buf[5]<0) ? 1 : -1
      end
      if rcv.pherr>10
	rcv.phase=7
	rcv.pherr=0
      elseif rcv.pherr<-10
	rcv.phase=9
	rcv.pherr=0
      else
	rcv.phase=8
      end
    end
  end
  ret
end

end
