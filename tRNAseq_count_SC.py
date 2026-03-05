import argparse
import datetime
import os
import statistics

import pysam
import pandas
from Bio import SeqIO

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

parser = argparse.ArgumentParser(
    prog="Analysis of Illumina tRNA sequencing",
    usage="python tRNAseq_count_GRCh38.py -f <bam_file_name> -o <output_prefix> -g <Genome_Fasta> -tp <tRNA_position_file>",
    description="sample script: python tRNAseq_count_GRCh38.py -f SRR25322361_mapped_unique_sorted.bam -o SRR25322361 -g GRCh38_tRNA.fa -tp GRCh38_tRNA_position.xlsx",
    epilog="end",
    add_help=True,
)

parser.add_argument("-f", "--file", type=str, help="Bam File name")
parser.add_argument("-o", "--out", type=str, help="output File name prefix")
parser.add_argument("-g", "--genome", type=str, help="Genome Fasta File name")
parser.add_argument("-tp", "--tRNA_pos", type=str, help="tRNA position File name")

args = parser.parse_args()

def read_fasta_file(filename):
    sequences = []
    for record in SeqIO.parse(filename, "fasta"):
        sequences.append(record)
    return sequences

def tRNA_base_pos(tRNApos,chrom,seq,pos):
    offset = 19
    		
    if 'tRNA-His' in chrom:
        offset = 20
        
    if pos >= 19 and len(seq.seq)-16 >= pos and chrom in tRNApos.index:
        chrom_posinfo = tRNApos.loc[chrom, tRNApos.columns[range(144,288)]]
        chrom_seqinfo = tRNApos.loc[chrom, tRNApos.columns[range(0,144)]]
        chrom_posinfo_df=pandas.DataFrame(chrom_posinfo)
        chrom_seqinfo_df=pandas.DataFrame(chrom_seqinfo)
        chrom_posinfo_df.reset_index(inplace=True)
        chrom_seqinfo_df.reset_index(inplace=True)
        posID = pos - offset
        if not chrom_posinfo_df.loc[chrom_posinfo_df[chrom]== posID,].empty:
            pos=chrom_posinfo_df.loc[chrom_posinfo_df[chrom]== posID,].index
            Hit=chrom_seqinfo_df.iloc[pos]
            return [Hit[chrom].iloc[-1],chrom_seqinfo_df.iloc[pos]['index'].iloc[-1]]
        else:
            return ['','']
    else:
        return ['','']

def count(pileupcolumn,seq,insertion1):
    cnt = {'A':0, 'T':0,'C':0,'G':0,'total':0,'misincorporation':0,'deletion':0,'insertion':insertion1}
    insertion1 = 0
    for pileupread in pileupcolumn.pileups:
        if not pileupread.is_del and not pileupread.is_refskip:
            for letter in pileupread.alignment.query_sequence[pileupread.query_position]:
                cnt[letter] += 1
                cnt['total'] += 1
                if not letter == seq.seq[pileupcolumn.pos] and not seq.seq[pileupcolumn.pos] == "N":
                    cnt['misincorporation'] += 1
        if pileupread.is_del and not pileupread.is_refskip:
            cnt['deletion'] += 1   
            cnt['total'] += 1       
        if pileupread.indel > 0:
            insertion1 += 1
    if cnt['total'] == 0:
        misrate = 0
        delrate = 0
    else:
        misrate = 100. * cnt['misincorporation'] / cnt['total']
        delrate = 100. * cnt['deletion'] / cnt['total']
    cnt["misincorporation_rate"] = "%.2f" % (misrate)
    cnt["deletion_rate"] = "%.2f" % (delrate)
    return cnt,insertion1

def RTstop_count(df,window=5):
    if df.empty:
        df['RTstop']=0
    else:
        RTstoplist=[0,]
        for pos in df["genome_position"][1:-1]:
            RTstop=0
            dfext = df.loc[(pos <= df["genome_position"]) & (df["genome_position"]<= pos+2),]
            if min(dfext["total"])>=1 and max(dfext["total"])>=100 and len(dfext) == 3:
                read_list=[]
                for dist in range(0,window+1,1):
                    if not df.loc[df["genome_position"] == (pos+dist)].empty:
                        read = df.loc[df["genome_position"] == (pos+dist)]["total"] + df.loc[df["genome_position"] == (pos+dist)]["deletion"]
                        read_list.append(read.iloc[-1])
                    else:
                        read_list.append(0)
                RTstop_list=[]
                for dist in range(0,len(read_list)-1):
                    if max(read_list[dist:(dist+2)])>=100 and min(read_list[dist:(dist+2)])>=10:
                        RTstop_dn = read_list[dist]/read_list[dist+1]
                        RTstop_list.append(RTstop_dn)
                read_list2=[]
                for dist in range(-window,0,1):
                    if not df.loc[df["genome_position"] == (pos+dist)].empty:
                        read = df.loc[df["genome_position"] == (pos+dist)]["total"] + df.loc[df["genome_position"] == (pos+dist)]["deletion"]
                        read_list2.append(read.iloc[-1])
                    else:
                        read_list2.append(0)
                for dist in range(0,len(read_list2)-1):
                    if max(read_list2[dist:(dist+2)])>=100 and min(read_list2[dist:(dist+2)])>=10:
                        RTstop_dn = read_list2[dist]/read_list2[dist+1]
                        RTstop_list.append(RTstop_dn)
                if len(RTstop_list)>=2:
                    r1 = df.loc[df["genome_position"] == (pos)]["total"] + df.loc[df["genome_position"] == (pos)]["deletion"]
                    r2 = df.loc[df["genome_position"] == (pos+1)]["total"] + df.loc[df["genome_position"] == (pos+1)]["deletion"]
                    RTstop_up = r1.iloc[-1]/r2.iloc[-1]
                    RTstop = 100. * (statistics.median(RTstop_list[1:])-RTstop_up)
            RTstoplist.append(RTstop)
        RTstoplist.append(0)
        df['RTstop'] = RTstoplist

def plot_all(tRNApos, df, seq, RunID):
    if seq.id in tRNApos.index:
        ext = df[~df['tRNA_pos'].isin([''])]
        fig = plt.figure(figsize=(16, 4))
        ax1 = fig.subplots()
        ax2 = ax1.twinx()

        ax1.plot(ext['tRNA_pos'], [float(s) for s in ext['total']], label='total reads', color='r')
        ax1.set_ylim(0, ax1.get_ylim()[1] * 1.1)
        ax1.set_ylabel('Counts')

        ax2.plot(ext['tRNA_pos'], [float(s) for s in ext['misincorporation_rate']], label='misincorporation')
        ax2.plot(ext['tRNA_pos'], [float(s) for s in ext['deletion_rate']], label='deletion')
        ax2.plot(ext['tRNA_pos'], [float(s) for s in ext['RTstop']], label='RTStop')
        ax2.set_ylim(0, 100)
        ax2.set_ylabel('Mutation Rate')
        ax2.grid(True)

        ax1.legend(bbox_to_anchor=(1, 0.85), loc='upper right', borderaxespad=0.5)
        ax2.legend(bbox_to_anchor=(1, 0.7), loc='upper right', borderaxespad=0.5)

        plt.title(seq.id)
        plt.rcParams["font.size"] = 15
        plt.xlabel('tRNA base')
        plt.xticks(ext['tRNA_pos'], ext['tRNA_base'])
        for tick in ax1.get_xticklabels():
            tick.set_rotation(90)


        plt.savefig(RunID + "/plot/" + seq.id + ".pdf", bbox_inches='tight')

  

        plt.clf()
        plt.close("all")


def all_res(seq,bamfile,tRNApos,RunID):
    chrom = seq.id
    df = pandas.DataFrame(index=[])
    for pileupcolumn in bamfile.pileup(chrom):
        record = pandas.Series(data = chrom, index = ['chromosome'])
        record["genome_base"] = seq.seq[pileupcolumn.pos]
        record["genome_position"] = pileupcolumn.pos
        record_tmp1 = pandas.Series(data = tRNA_base_pos(tRNApos,chrom,seq,pileupcolumn.pos), index=['tRNA_base','tRNA_pos'])
        insertion1 = 0
        record_tmp2 = count(pileupcolumn,seq,insertion1)[0]
        insertion1 = count(pileupcolumn,seq,insertion1)[1]
        record = pandas.concat([record,record_tmp1,pandas.Series(data = record_tmp2)])
        df = pandas.concat([df,record.to_frame().T])
    if not df.empty:
        RTstop_count(df)
        plot_all(tRNApos,df,seq,RunID)
    return df

def out_dir_create(dir):
    if not os.path.exists(dir):
        os.makedirs(dir)

def export_data(outname,df):
    if not df.empty:
        if not os.path.isfile(outname):
            df.to_csv(outname, mode='a', header=True, index=False)
        else:
            df.to_csv(outname, mode='a', header=False, index=False)

def main():
    out_dir_create(args.out)
    logname = args.out + '/' + args.out.split(sep="/")[-1] +'.log'
    with open(logname, 'w') as f:
        print('Start '+args.out+' analysis at ' + str(datetime.datetime.now()), file=f)

        sequences = read_fasta_file(args.genome)
        tRNApos = pandas.read_excel(args.tRNA_pos,sheet_name='Sequences',index_col=[0])
        newcols = dict(zip(tRNApos.columns, tRNApos.columns.astype(str)))
        tRNApos.rename(columns=newcols, inplace=True)
        
        bamfile=pysam.AlignmentFile(args.file,"rb")
        
        out_dir_create(args.out )
        out_dir_create(args.out + '/plot')
        
        outname1 = args.out + "/"+ args.out.split('/')[-1] +"_unique_count_output.csv"
        outname2 = args.out + "/" + args.out.split('/')[-1] +"_unique_misincorporation_rate_output.csv"

        for seq in sequences:
            df = pandas.DataFrame([[seq.id, bamfile.count(seq.id)]], columns=['chromosome', 'counts'])
            export_data(outname1, df)

            df = all_res(seq,bamfile,tRNApos,args.out)
            export_data(outname2,df)
            print('\t'+seq.id+' analyzed at ' + str(datetime.datetime.now()), file=f)
        
        print('Finish '+args.out+' analysis at ' + str(datetime.datetime.now()), file=f)
        print('\n', file=f)

if __name__ == "__main__":
    main()
