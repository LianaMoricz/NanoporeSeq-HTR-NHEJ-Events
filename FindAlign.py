from Bio import SeqIO
import sys
import csv
from tkinter import Tk, filedialog
import os
import pysam
from Bio.Seq import Seq

def lookatSAM(filename, Reference, AnchorForward):

    resultlist = []
    alignmentlist = []

    ReferenceAnchorPosition = Reference.find(AnchorForward)
    if ReferenceAnchorPosition == -1:
        print("Error: Anchor sequence not found in reference!")
        return [], []
    

    csstart = ReferenceAnchorPosition + len(AnchorForward)  #after anchor
    csend = csstart + 12
    csexpected = Reference[csstart:csend]  # = "GCTGAATGCCCT"
    
    crstart = csend + 19  #19bp after CS deletion
    crend = crstart + 3
    crexpected = Reference[crstart:crend]  # =  "GGC"

    print(f"Anchor at: {ReferenceAnchorPosition}")
    print(f"CS region ({csstart}-{csend}): {csexpected}")
    print(f"CR region ({crstart}-{crend}): {crexpected}")

    with pysam.AlignmentFile(filename, "r") as samfile:
        for read in samfile:
            if read.is_unmapped:
                continue
            
            currseq = read.query_sequence
            if not currseq:
                continue

            #orientation from SAM flag
            Orient = '-' if read.is_reverse else '+'
            
            #If reverse, reverse complement
            if Orient == '-':
                currseq = str(Seq(currseq).reverse_complement())

            #aligned pairs
            pairaligned = read.get_aligned_pairs()
            
            #find where the anchor maps in the read using reference position
            aPosition = None
            for readIdx, refIdx in pairaligned:
                if refIdx == ReferenceAnchorPosition and readIdx is not None:
                    aPosition = readIdx
                    break
            
            if aPosition is None:
                resultlist.append({
                    'rName': read.query_name,
                    'Class': 'Unknown',
                    'aPosition': None,
                    'Orient': Orient
                })
                continue
            

           

            #alignments
            rPosition = read.reference_start


            alignedRead = []
            alignedReference = []
            #refidx = rPosition

            for readidxpaired, refidxpaired in pairaligned:
                if readidxpaired is not None and refidxpaired is not None:
                    alignedRead.append(currseq[readidxpaired])
                    #make sure not longer then ref length.
                    if refidxpaired - rPosition < len(Reference):
                        alignedReference.append(Reference[refidxpaired - rPosition])
                    else:
                        alignedReference.append('-')
                elif readidxpaired is not None:
                    alignedRead.append(currseq[readidxpaired])
                    alignedReference.append('-')
                elif refidxpaired is not None:
                    alignedRead.append('-')
                    if refidxpaired - rPosition < len(Reference):
                        alignedReference.append(Reference[refidxpaired - rPosition])
                    else:
                        alignedReference.append('-')
                    

            readalignedstr = ''.join(alignedRead)
            refalignedstr = ''.join(alignedReference)

            # A4 gRNA: CCGCAGGGCATCCAAGTATCGCC the 3 bp deletion is at the GGC in CR alleles. if only 3bp deletion here and rest is reference, CR. 
            # CR/NHEJ NOT have a 12bp deletion right after the anchor sequence at bases GCTGAATGCCCT after anchor 
            # CS will have a 12BP deletion here. ^
            # If no 12Bp deletion: it is CR/NHEJ. If there is only a 3bp deletion at the CR position, then it is CR. If there are other deletions anywhere else, is NHEJ. 
            #IF neither 12BP and 3Bp deletion, = other for now. 

            #grna = "CCGCAGGGCATCCAAGTATCGCC"
            #csdeletion = "GCTGAATGCCCT"
            #last base of CS deletion is 19bp upstream of the start base of cr deletion
            #crdeletion = "GGC"

            csposinref = csstart - rPosition #refalignedstr.find(csdeletion)
            crposinref = crstart - rPosition #Erefalignedstr.find(crdeletion)

            #Variables
            #Has12BPDel = False #all bases are not deletions at this position (Yet)
            #Has3BPDel = False 

            
            if csposinref < 0 or csposinref + 12 > len(refalignedstr) or crposinref < 0 or crposinref + 3 > len(refalignedstr):
                #any part not covered
                resultlist.append({
                    'rName': read.query_name,
                    'Class': 'DoesNotCover',
                    'aPosition': aPosition,
                    'Orient': Orient
                 })
                continue



            # if csposinref != -1 and csdeletion in readalignedstr[csposinref:csposinref+len(csdeletion)]:
            #     Has12BPDel = False # CS region present, NO 12bp deletion
            # else:
            #     Has12BPDel = True # has 12bp deletion

            # if crposinref != -1 and crdeletion in readalignedstr[crposinref:crposinref+len(crdeletion)]:
            #     Has3BPDel = False # CR site present,  NO 3bp deletion
            # else:
            #     Has3BPDel = True #has 3bp deletion

            csreadregion = readalignedstr[csposinref:csposinref+12]
            nummatches = sum(1 for a,b in zip(csreadregion, csexpected) if a == b)
            numdashes12 = csreadregion.count('-')

            # if nummatches >= 5:
            #     Has12BPDel = False  # CS region present, NO 12bp deletion
            # else:
            #     Has12BPDel = True   # has 12bp deletion

            if numdashes12 >= 8:  # Mostly dashes = has 12bp deletion
                Has12BPDel = True
                
            elif nummatches >= 8:  # Mostly matches expected = no 12bp deletion
                Has12BPDel = False
                
            else:
                if numdashes12 > nummatches:
                    Has12BPDel = True
                else:
                    Has12BPDel = False


            # Check for 3bp deletion at CR region
            crreadregion = readalignedstr[crposinref:crposinref+3]
            numcrmatches = sum(1 for a,b in zip(crreadregion, crexpected) if a == b)
            numdashes3 = crreadregion.count('-')


            if numdashes3 >= 2:
                Has3BPDel = True  #3bp deletion
            else:
                Has3BPDel = False    # has no 3bp deletion
        

            
            #other indels
            otherindels = False
            indelcount = 0


            #if crposinref > 0:
                #after the 12bp deletion region + 19
            betweenstart = max(0, crposinref - 19)
            betweenend = crposinref
                    
                    # chek each position for indels
                    #if betweenstart >= 0:
            for i in range(betweenstart, betweenend):
                if i < len(readalignedstr) and readalignedstr[i] == '-':
                    indelcount +=1

            if (otherindels == False): # and crposinref >= 0:
                    afterstart = crposinref + 3
                    afterend = afterstart + 20
                    for i in range(afterstart, afterend):
                        if i < len(readalignedstr) and readalignedstr[i] == '-':
                            indelcount +=1
            
            if indelcount >= 5:
                otherindels = True
            else:
                otherindels = False
            
            print(f"Read: {read.query_name[:20]}")
            print(f"csposinref: {csposinref}")
            print(f"csreadregion: '{csreadregion}'")
            print(f"numdashes12: {numdashes12}")
            print(f"Has12BPDel: {Has12BPDel}")


            if Has12BPDel:
                if otherindels == True:
                    Class = "NHEJ" #has 12bp del, has other dels
                    
                else:
                    if not Has3BPDel: 
                        if not otherindels:
                            Class = "CS" #has 12bp Del, no 3bp del 
                            
                    else:
                        Class = "NHEJ"#has 12bp del, and 3bp del
                        
            else: #does not have 12BP del:
                if Has3BPDel:
                    if not otherindels:
                        Class = "CR" #does not have 12BP del, and has 3bp del and no other
                    else:
                        Class = "Other"
                else:
                    Class = "Other"


            resultlist.append({
                'rName': read.query_name,
                'Class': Class,
                'aPosition': aPosition,
                'Orient': Orient,
                'rPosition': rPosition,
                'mapq': read.mapping_quality
            })
            
            #Store alignment
            alignmentlist.append({
                'rName': read.query_name,
                'Class': Class,
                'Reference': refalignedstr,
                'Read': readalignedstr,
                'length': len(currseq)
            })

    return resultlist, alignmentlist


def main():
    #Use sam files, anchor sequence is in reference (should be once)
    #Reference = "GTTCCGGTGCCGGAAAGACGACCCTGCTGAATGCCCTTGCCTTTCGATCGCCGCAGGGCATCCAAGTATCGCCATCCGGGATGCGACTGCTCAATGGCCAACCTGTGGACGCCAAGGAGATGCAGGCCAGGTGCGCCTATGTCCAGCAGGATGACCTCTTTATCGGCTCCCTAACGGCCAGGGAACACCTGATTTTCCAAGCCATGGTGCGGATGCCACGACATCTGACCTATCGGCAGCGAGTGGCCCGCGTGGATCAGGTGATCCAGGAGCTTTCGCTCAGCAAATGTCAGCACACGATCATCGGTGTGCCCGGCAGGGTGAAAGGTC" # is 330bp)
    AnchorForward = "GTTCCGGTGCCGGAAAGACGACCCT"

    with open("White-refeditedFASTA.fa", "r") as f:
        next(f)  #header
        Reference = ''.join(line.strip() for line in f)
    print(f"Loaded reference of length: {len(Reference)} bp")

    #csdeletion = "GCTGAATGCCCT"
    #crdeletion = "GGC"
    #grna = "CCGCAGGGCATCCAAGTATCGCC"
    
    print(f"AnchorForward found at: {Reference.find(AnchorForward)}")


    root = Tk()
    root.withdraw()
    # filename is the sam file
    print("Select sam")
    filename = filedialog.askopenfilename(
        title="Select sam",
        filetypes=[("SAM files", "*.sam")]
    )
    if not filename:
        print("none")
        sys.exit(1)

    #ultimately count and classify the CR, CS (with12B) and NHEJ events 

    # allresults = []
    # allalignments = []

    result, alignm = lookatSAM(filename, Reference, AnchorForward)

    totalreads = len(result)
    counts = {}
    for r in result:
        counts[r['Class']] = counts.get(r['Class'], 0) + 1
    
    classified = totalreads - counts.get('Unknown', 0)
    base = os.path.splitext(filename)[0]

    
    with open(f"{base}-Summary.txt", 'w') as f:
        f.write("SUMMARY\n")
        f.write("=======\n\n")
        f.write(f"Total Reads: {totalreads}\n")
        f.write(f"Classified Reads: {classified}\n")
        f.write(f"Unclassified Reads: {counts.get('Unknown', 0)}\n\n")
        f.write("Classification Results:\n")
        for cat in ['CS', 'CR', 'NHEJ', 'Other', 'Unknown']:
            count = counts.get(cat, 0)
            percentage = (count / totalreads * 100) if totalreads > 0 else 0
            f.write(f"{cat}: {count} ({percentage:.1f}%)\n")
    
    print(f"Saved summary to {base}-Summary.txt")

    #Category files
        #Category files
    categories = {'CR': [], 'CS': [], 'NHEJ': [], 'Other': []}
    
    for align in alignm:
        if align['Class'] in categories:
            categories[align['Class']].append(align)
    
    for cat, aligns in categories.items():
        if aligns:
            with open(f"{base}-{cat}.txt", 'w') as f:
                for align in aligns:
                    f.write(f"Read ID: {align['rName']}\n")
                    f.write(f"Classification: {align['Class']}\n\n")
                    
                    # Format the alignment in blocks of 60bp for readability
                    ref = align['Reference']
                    read = align['Read']
                    
                    for i in range(0, len(ref), 100):
                        ref_block = ref[i:i+100]
                        read_block = read[i:i+100]
                        
                        # Add position markers
                        f.write(f"Ref {i:4d}: {ref_block}\n")
                        f.write(f"Read {i:4d}: {read_block}\n")
                        
                        # Add match/mismatch line
                        match_line = ''
                        for j in range(min(len(ref_block), len(read_block))):
                            if ref_block[j] == read_block[j]:
                                match_line += '|'
                            else:
                                match_line += ' '
                        f.write(f"         {match_line}\n\n")
                    
                    f.write(f"Length: {align['length']}bp\n")
                    f.write("=" * 150 + "\n\n")
            print(f"Saved {len(aligns)} {cat} alignments to {base}-{cat}.txt")



    outputfile = f"{base}_classification.csv"
    with open(outputfile, 'w', newline='') as csvfile:
        fieldnames = ['rName', 'Class', 'aPosition', 'Orient', 'rPosition', 'mapq']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(result)
    print(f"Saved detailed results to {outputfile}")


    return

if __name__ == "__main__":
    main()