#!/usr/bin/python3

####ITDetect v.1.4 (2021.04.30)####
##Heejun Jang (starz77@snu.ac.kr)##
##Sungyoung Lee (me@lsy.io)##

from sys import argv
current = []
input1 = []
input2 = []
input3 = []
output1 = []
output2 = []
output3 = []
txt1 = []
extxt = []
vcf1 = []
exvcf = []
header = []
range1 = []

with open(argv[1]) as FILE:
    for line in FILE:
        current = line.strip().split("\t")
        input1.append(current)

with open(argv[2]) as FILE:
    for line in FILE:
        current = line.strip().split("\t")
        range1.append(current)
        

header = ["Chrom", "StartPos", "Ref", "Alt", "TotalReadCount", "RefReadCount", "AltReadCount", "VAF", "AR", "DupSize", "Insertion", "Gene"]
output2.append(header)

ecnt = int(argv[3])

for w in range(0,15):
    output3.append(input1[w])

for x in range(0,len(range1)):
    start = int(range1[x][2])
    end = int(range1[x][3])
    for y in range(15,len(input1)):
        if int(input1[y][1]) >= start and int(input1[y][1]) <= end:
            input2.append(input1[y])
        else:
            continue
    

for z in range(0,len(input2)):
    txt1.append(input2[z][0])
    txt1.append(input2[z][1])
    txt1.append(input2[z][3])
    txt1.append(input2[z][4])
    info1=input2[z][7].split(";")
    Raw1=info1[0].split("=")
    txt1.append(Raw1[1])
    Ref1=info1[1].split("=")
    txt1.append(Ref1[1])
    Alt1=info1[2].split("=")
    txt1.append(Alt1[1])
    Vaf1=info1[3].split("=")
    txt1.append(Vaf1[1])
    Ar1=info1[4].split("=")
    txt1.append(Ar1[1])
    Dup1=info1[5].split("=")
    txt1.append(Dup1[1])
    Ins1=info1[6].split("=")
    txt1.append(Ins1[1])
    Gene1=info1[7].split("=")
    txt1.append(Gene1[1])
    extxt=txt1[:]
    input3.append(extxt)
    txt1=[]

if len(input3) == 1:
    output2.append(input3[0])
else:
    for i in range(0,len(input3)):
        r1 = input3[i]
        for j in range(0,len(input3)):
            r2 = input3[j]
            if r1 == r2:
                continue
            else:
                if int(r2[6]) >= int(r1[6]):
                    if int(r1[6]) <= ecnt and int(r2[6]) <= ecnt:
                        continue
                    elif int(r1[6]) <= ecnt and int(r2[6]) > ecnt:
                        r1 = r2[:]
                        continue
                    elif int(r1[6]) > ecnt and int(r2[6]) > ecnt:
                        if int(r1[6]) > int(r2[6]):
                            continue
                        else:
                            if abs(int(r1[1])-int(r2[1])) >= abs(int(r1[9])-int(r2[9])):
                                r1 = r2[:]
                    else:
                        r1 = r2[:]
                        continue
                else:
                    continue
        output1.append(r1)

            
           
output1 = list(set([tuple(v) for v in output1]))
output1 = list(list(v) for v in output1)

for e in range(0,len(output1)):
    output2.append(output1[e])

if len(input3) == 1:
    for v in range(0,len(input3)):
        vcf1.append(input3[v][0])
        vcf1.append(input3[v][1])
        vcf1.append(".")
        vcf1.append(input3[v][2])
        vcf1.append(input3[v][3])
        vcf1.append(".")
        vcf1.append(".")
        vcf1.append("RawReadCount="+input3[v][4]+";RefReadCount="+input3[v][5]+";AltReadCount="+input3[v][6]+";VAF="+input3[v][7]+";AR="+input3[v][8]+";DupSize="+input3[v][9]+";Insertion="+input3[v][10]+";Gene="+input3[v][11])
        exvcf = vcf1[:]
        output3.append(exvcf)
        vcf1 = []
else:
    for v in range(0,len(output1)):
        vcf1.append(output1[v][0])
        vcf1.append(output1[v][1])
        vcf1.append(".")
        vcf1.append(output1[v][2])
        vcf1.append(output1[v][3])
        vcf1.append(".")
        vcf1.append(".")
        vcf1.append("RawReadCount="+output1[v][4]+";RefReadCount="+output1[v][5]+";AltReadCount="+output1[v][6]+";VAF="+output1[v][7]+";AR="+output1[v][8]+";DupSize="+output1[v][9]+";Insertion="+output1[v][10]+";Gene="+output1[v][11])
        exvcf = vcf1[:]
        output3.append(exvcf)
        vcf1 = []


# PATCH v1.0.4: append derived net insertion length to filtered VCF and TSV.
# Existing event selection and all original columns are unchanged.
def _net_length(ref, alt, dup, ins):
    ins_len = 0 if ins in ("", ".", "-") else len(ins)
    net_len = int(dup) + ins_len
    allele_len = len(alt) - len(ref)
    qc = "PASS" if net_len == allele_len else "REVIEW"
    return ins_len, net_len, qc

# output2 contains the header and retained results; output3 contains VCF header+records.
output2[0].extend(["Insertion_Length", "NetInsertionLength", "Length_QC"])
for row in output2[1:]:
    ilen, net, qc = _net_length(row[2], row[3], row[9], row[10])
    row.extend([str(ilen), str(net), qc])

for row in output3:
    if row and not row[0].startswith("#") and len(row) >= 8:
        info = dict(item.split("=", 1) for item in row[7].split(";") if "=" in item)
        if "DupSize" not in info or "Insertion" not in info:
            raise ValueError("VCF record missing DupSize or Insertion")
        ilen, net, qc = _net_length(row[3], row[4], info["DupSize"], info["Insertion"])
        row[7] += ";Insertion_Length={};NetInsertionLength={};Length_QC={}".format(ilen, net, qc)

# VCF INFO definitions inserted before the #CHROM header, if present.
_info_headers = [
    ['##INFO=<ID=Insertion_Length,Number=1,Type=Integer,Description="Length of the additional insertion sequence in bases">'],
    ['##INFO=<ID=NetInsertionLength,Number=1,Type=Integer,Description="DupSize plus Insertion_Length in bases; not a reading-frame assertion">'],
    ['##INFO=<ID=Length_QC,Number=1,Type=String,Description="PASS if NetInsertionLength equals ALT minus REF length; otherwise REVIEW">']
]
_chrom_idx = next((i for i, row in enumerate(output3) if row and row[0].startswith("#CHROM")), None)
if _chrom_idx is not None:
    output3[_chrom_idx:_chrom_idx] = _info_headers

out = open(argv[1]+".filtered.vcf","w")
for a in output3:
    final = ""
    for q in range(0, len(a)):
        if q == len(a)-1:
            final += str(a[q])
            continue
        else :
            final += str(a[q])+"\t"
            continue
    out.write(final)
    out.write('\n')
out.close()


out = open(argv[1]+".filtered.result.txt","w")
for b in output2:
    final = ""
    for q in range(0, len(b)):
        if q == len(b)-1:
            final += str(b[q])
            continue
        else :
            final += str(b[q])+"\t"
            continue
    out.write(final)
    out.write('\n')
out.close()
