## match and edit reads
# methylated cytosine = T
# unmethylated cytosine = C
# A/G/T = A
# (missing data = N)
import re
import argparse
parser = argparse.ArgumentParser(description = "Matching methylation and edit sam file")
parser.add_argument("--pathToSam", help="Path to sam file", default = "./")
parser.add_argument("--output", help="Full path to output sam file", default = "./")
args = parser.parse_args()
print("Matching...")
outputDest = args.output
samIntermediate = open(outputDest, "w")
pathToSam = args.pathToSam
readNumber = 0
filterNumber = 0
readLength = 0
firstBP = float("inf")
lastBP = 0
maxReadLength = 0
with open(pathToSam, "r") as samfile:
	for linesam in samfile:
		#if "@SQ" in linesam.split("\t")[0] or "@HD" in linesam.split("\t")[0] or "@RG" in linesam.split("\t")[0]:
		if linesam.split("\t")[0][0] == "@":
			samIntermediate.write(linesam)
			continue
		if len(linesam.split("\t")) < 10:
			filterNumber += 1
			continue
		if linesam.split("\t")[9] == "*":
			filterNumber += 1
			continue
		readNumber += 1
		if firstBP > int(linesam.split("\t")[3]):
			firstBP = int(linesam.split("\t")[3])
		seq = list(linesam.split("\t")[9])
		readLength = readLength + len(seq)
		if lastBP < (int(linesam.split("\t")[3]) + len(seq)):
			lastBP = int(linesam.split("\t")[3]) + len(seq)
		
		if len(seq) > maxReadLength: 
			maxReadLength = len(seq)

		if "Mm:Z:C+m" in linesam:
			meth = linesam[linesam.index("Mm:Z:C+m,"):].split("\t")[0]
			meth = meth.split("Mm:Z:C+m,")[1]
			meth = meth[:-1].split(",")
			meth = [int(i) for i in meth]
			qual = linesam[linesam.index("Ml:B:C"):].split("\t")[0]
			qual = qual.split("Ml:B:C,")[1]
			qual = qual.split(",")
			qual = [int(i) for i in qual]
			cIdx = []
			i = 0

			if linesam.split("\t")[1] == '16':
				# reverse strand
				seq = seq[::-1]
				# collect indices of G in reverse strand
				while True:
					try:
						cIdx.append(seq.index("G", i))
						i = seq.index("G", i) + 1
					except ValueError as e:
						break

				# calculate indices of methylated Cs
				methIdx = []
				i = 0
				for m in meth:
					methIdx.append(cIdx[i+m])
					i = i + m + 1

				meth = []
				for m in methIdx:
					# substract 1 for 0-based index
					# substract 1 to point to C instead of G
					meth.append(len(seq) - m - 2)

				seq = seq[::-1]
			else:
				# forward strand
				# collect indices of Cs
				while True:
					try:
						cIdx.append(seq.index("C", i))
						i = seq.index("C", i) + 1
					except ValueError as e:
						break

				methIdx = []
				i = 0
				for m in meth:
					methIdx.append(cIdx[i+m])
					i = i + m + 1
				
				meth = methIdx

			methylation = []
			uncertain = []
			# filter quality of modification call
			# 26 = 0.1, 51 = 0.2, 77 = 0.3, 102 = 0.399, 128 = 0.5, 153 = 0.6, 180 = 0.7, 205 = 0.8, 231 = 0.9, 243 = 0.95
			for n in range(len(meth)): 
				if qual[n] > 180: 
					methylation.append(meth[n])
				elif qual[n] > 180: 
					uncertain.append(meth[n])

		SEQ = seq
		for n in range(len(seq)):
			if seq[n] == "A" or seq[n] == "G" or seq[n] == "T":
				seq[n] = "A"
			elif seq[n] == "C" and SEQ[(n-1)] == "G":
				seq[n] = "A"
			elif seq[n] == "C" and n in methylation:
				seq[n] = "T"
			elif seq[n] == "C" and n in uncertain: 
				seq[n] = "N"
			else:
				seq[n] = "C"
		sam = linesam.split("\t")
		sam[9] = "".join(seq)
		sam = "\t".join(sam)
		samIntermediate.write(sam)

samIntermediate.close()
print(readNumber, "reads were edited")
print(filterNumber, "reads were filtered out")
print("Length of region: ", (int(lastBP) - int(firstBP)))
print("Average read length: ", readLength / readNumber)
coverage = (readLength/readNumber) * readNumber / (lastBP - firstBP)
print("Average coverage of ", coverage, "X")
print("Maximum read Length: ", maxReadLength)