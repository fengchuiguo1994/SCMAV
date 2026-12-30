import sys
import pysam

def readSam(insamfile):
    if insamfile.endswith((".bam",".sam.gz")):
        insam = pysam.AlignmentFile(insamfile,'rb')
    elif insamfile.endswith(".sam"):
        insam = pysam.AlignmentFile(insamfile,'r')
    else:
        raise ValueError("the input sam/bam file is not end with sam or bam!")
    return insam

def writeSam(outsamfile,header):
    if outsamfile.endswith(".bam"):
        outsam = pysam.AlignmentFile(outsamfile,'wb',header=header)
    elif outsamfile.endswith(".sam"):
        outsam = pysam.AlignmentFile(outsamfile,'w',header=header)
    else:
        raise ValueError("the output sam/bam file is not end with sam or bam!")
    return outsam

def detPM(mystr):
    if mystr == "noallele":
        return "noallele"
    mylist = mystr.split(";")
    if mylist.count("P") >= mylist.count("M") * 4: # 80%
        return "P"
    elif mylist.count("M") >= mylist.count("P") * 4:
        return "M"
    else:
        return "amb"

for infile in sys.argv[1].split(","):
    fin = readSam(infile)
    for read1 in fin:
        read2 = next(fin)
        flag1 = detPM(read1.get_tag("AL"))
        flag2 = detPM(read2.get_tag("AL"))
        strand1 = "+"
        if read1.is_reverse:
            strand1 = "-"
        strand2 = "+"
        if read2.is_reverse:
            strand2 = "-"
        mapq = read1.mapping_quality
        if mapq > read2.mapping_quality:
            mapq = read2.mapping_quality
        if flag1 == "noallele" and flag2 == "noallele":
            continue
        elif flag1 == "amb" or flag2 == "amb":
            continue
        else:
            if flag1 == "noallele":
                if read1.reference_name == read2.reference_name:
                    if flag2 == "M":
                        print("{0}-{1}\t{2}\t{3}\t{4}-{1}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, "M", read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1))
                    elif flag2 == "P":
                        print("{0}-{1}\t{2}\t{3}\t{4}-{1}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, "P", read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1))
                    else:
                        print(read1)
                        sys.exit("error1")
                else:
                    pass
            elif flag2 == "noallele":
                if read1.reference_name == read2.reference_name:
                    if flag1 == "M":
                        print("{0}-{1}\t{2}\t{3}\t{4}-{1}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, "M", read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1))
                    elif flag1 == "P":
                        print("{0}-{1}\t{2}\t{3}\t{4}-{1}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, "P", read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1))
                    else:
                        print(read1)
                        sys.exit("error2")
                else:
                    pass
            elif flag1 == flag2:
                print("{0}-{1}\t{2}\t{3}\t{4}-{13}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, flag1, read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1, flag2))
            elif flag1 != flag2:
                print("{0}-{1}\t{2}\t{3}\t{4}-{13}\t{5}\t{6}\t{7}\t{8}\t{9}\t{10}\t{11}\t{12}".format(read1.reference_name, flag1, read1.reference_start, read1.reference_end, read2.reference_name, read2.reference_start, read2.reference_end, read1.query_name, mapq, strand1, strand2, read1.get_tag("CB"), 1, flag2))
            else:
                print(read1)
                sys.exit("error3")
sys.stdout.close()