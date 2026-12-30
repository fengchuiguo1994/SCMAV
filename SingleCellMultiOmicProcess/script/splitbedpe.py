import sys

import gzip
def readFile(infile):
    if infile.endswith((".gz","gzip")):
        fin = gzip.open(infile,'rt')
    else:
        fin = open(infile,'r')
    return fin
        
def writeFile(outfile):
    if outfile.endswith((".gz","gzip")):
        fout = gzip.open(outfile,'wt')
    else:
        fout = open(outfile,'w')
    return fout

mydict = {}
filedict = {}
fin = readFile(sys.argv[1])
for line in fin:
    if line.startswith("orig.ident"):
        continue
    tmp = line.strip().split()
    barcode = tmp[0]
    filemark = tmp[-2]
    if barcode not in mydict:
        mydict[barcode] = filemark
    else:
        sys.exit("error")
    if filemark not in filedict:
        filedict[filemark] = writeFile("{0}.{1}.bedpe.forncc".format(sys.argv[3],filemark))
fin.close()

fin = readFile(sys.argv[2])
for line in fin:
    tmp = line.strip().split()
    barocde = tmp[10]
    if barocde not in mydict:
        continue
    filedict[mydict[barocde]].write(line)
fin.close()

for k in filedict.keys():
    filedict[k].close()
