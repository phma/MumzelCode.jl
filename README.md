# Mumzel
Mumzel is a balanced line code with a code rate of 8/9, encoding 32 bits in 36 bits, of which 18 are zeros and 18 are ones. Besides four bytes, a codeword can encode three, two, or one byte, or optionally bit strings shorter than a byte. There are also control words, which consist of a group of 16777216 (which can be used in pairs to encode MAC addresses) and 15662593 other codes. There are two idle codes, also called syncwords, which are transmitted alternately when the line is idle.

*Mumzel* is from Lojban *mumyzel*, where *-mum-* means *five*, *-zel-* means *seven*, and *-y-* is an interfix.

# Structure
A Mumzel codeword consists of five seven-bit *letters* and a parity bit. Each letter has two, three, four, or five bits set. A letter encodes a *row* from 0 to 6 and a *column* from 0 to f, where 0-4 have 3 bits set, 5-7 have 2 bits set, 8-c have 4 bits set, and d-f have 5 bits set.

To encode a four-byte plaintext, first invert all bits if the high bit is set. Then split it into the low 14 bits and the next 17 bits. The low 14 bits are encoded with the *zel code*, which consists of all five-digit base-7 numbers with at most two zeros that do not consist entirely of fives and sixes. These restrictions reduce the 16807 five-digit base-7 numbers to 16384. A codeword with all letters from row 0 is used as an idle code.

The 17 bits are encoded by a combination of selecting columns for the letters and permuting them. The number of letters with 3 or 4 bits set, of which there are at least two in a codeword, is a multiple of 5, and the number of permutations of the five letters with each pattern is a multiple of 5, hence *-mum-*.

The maximum run length is 11, which occurs when transmitting syncwords. In an 11-bit run, the middle bit is always the parity bit; the longest run that can occur inside a codeword is 10.

# Comparison with other line codes
Other line codes are 8b/10b and 64b/66b (Mumzel being 32b/36b).

## Single-bit errors
A single-bit error in a Mumzel codeword always results in an error, which can be fed as erasures to four or more interleaved Reed-Solomon codes. In 8b/10b, it's fairly likely that a single-bit error results in a wrong decode of the byte it's in, but no error signal, followed a few bytes later by a disparity error on a byte that is actually correctly decoded. As Reed-Solomon tolerates twice as many erasures as wrong bytes, this can mess up error correction severely. In 64b/66b, a single-bit error in the preamble results in the whole eight-byte word being marked as an error, while a single-bit error in the data results in some fixed number of bits being wrong, with no indication of which they are.

## Upside-down signal
If the signal is upside-down, which can happen with some kinds of radios, a Mumzel decoder knows to turn it rightside-up as soon as it gets a syncword without a framing error. There are two syncwords; while the start and end, which are runs of 5 and 6 bits, are inverted from each other, the middle, which is the sequence `10101010101010101010`, is the same way up in both. In 8b/10b, the syncwords, called *comma symbols*, can be transmitted either way up, so the receiver doesn't know if the signal is upside-down. In 64b/66b, an upside-down signal will have data words look like control words and vice versa.

# Running this program
This Julia implementation is a runnable description of the code. It is not intended as an implementation, which should be done in a microcontroller or hardware.

In the project directory, run `julia --project` at the shell prompt, then in Julia run `using Mumzel`.
