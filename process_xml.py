#!/home/zchen/apps/env/easy353/bin/python3
# 2025.10.13
# Zed ZChen@rbge.org.uk


import re
import sys
import gzip
import copy
import argparse
import subprocess as sbp
import pandas as pd
from Bio import SeqIO
from Bio import Align
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq


def parse_GH_fam(infile,outdir):
  # Regular expressions to extract GH family numbers from various signature attributes
  # Pattern 1: "Glycosyl hydrolases family 18" -> family number 18
  gh_pattern1 = re.compile(r"Glycosyl hydrolases family (\d+)", re.IGNORECASE)
  # Pattern 2: "GH18_2" or "GH18" -> family number 18
  gh_pattern2 = re.compile(r"GH(\d+)", re.IGNORECASE)
  # Pattern 3: "Glyco_hydro_18" -> family number 18
  gh_pattern3 = re.compile(r"Glyco_hydro_(\d+)", re.IGNORECASE)
  description={'PF00723':'GH15','PF21331':'GH18','PF21365':'GH31','PF00128':'GH13','PF17801':'GH27','PF16657':'GH13',\
               'PF11790':'GH128','PF06964':'GH51','PF02806':'GH13','PF24793':'GH64','PF01204':'GH37','PF09260':'GH13',\
               'PF11852':'GH13','PF21156':'GH13','PF07821':'GH13','PF21702':'GH13','PF04041':'GH130','PF05691':'GH36',\
               'PF21307':'GH95','PF10435':'GH35','PF09154':'GH13','PF04616':'GH43','PF00933':'GH3','PF01670':'GH12', \
               'PF03659':'GH71','PF00704':'GH18', 'PF00150':'GH5', 'PF17678':'GH92', 'PF03663':'GH76', 'PF03200':'GH63', \
               'PF00722':'GH16', 'PF01074':'GH38', 'PF02015':'GH45','PF16499':'GH27', 'PF01532':'GH47', 'PF26113':'GH16', \
               'PF26113':'GH16', 'PF21104':'GH78', 'PF16483':'GH64', 'PF01915':'GH3', 'PF03639':'GH81','PF17652':'GH81', \
               'PF16923':'GH63', 'PF00251':'GH32', 'PF01301':'GH35', 'PF07748':'GH38', 'PF03632':'GH65', 'PF17137':'GH31', 'PF07971':'GH92'}
  def find_GH(tmp):
    family='UNKNOWN' #RESET FAMILY
    #print(tmp)
    combined=' '.join(tmp['combined'])
    match = gh_pattern1.search(combined)
    if match:
      family = match.group(1)
    else:
      match = gh_pattern2.search(combined)
      if match:
        family = match.group(1)
      else:
        match = gh_pattern3.search(combined)
        if match:
          family = match.group(1)
    if family !='UNKNOWN':
      tmp['GH']=f"GH{family}"
    else:
       tmp['GH']=description.get(tmp['pfam'].split('.')[0],'UNKNOWN')
  ####START###
  pfamdict={}
  for n,l in enumerate(open(infile)):
    if 'xref id' in l:
      if n ==0:
        tmp={}
      else:
        find_GH(tmp)
        tmp.pop('combined')
        pfamdict[f"motif_{n}"]=tmp
        #print(tmp['contig'], pfamdict[tmp['contig']])
        tmp={}
      contig=l.split('|')[1]
      copy=l.split('|')[5]
      pfam=l.split('|')[0].split('"')[1]
      tmp['contig']=contig
      tmp['copy']=copy
      tmp['pfam']=pfam
      tmp['GH']='GH'
      tmp['combined']=[]
      print(tmp)
    else:
      tmp['combined'].append(l.strip(' '))

  #GET THE LAST ONE
  find_GH(tmp)
  tmp.pop('combined')
  pfamdict[f"motif_{n}"]=tmp
  #print(tmp['contig'], pfamdict[tmp['contig']])
  unknown,ghs=[],[]
  for k,v in pfamdict.items():
    if v['GH']=='UNKNOWN':
      #print(k,v)
      unknown.append(v['pfam'].split('.')[0])
    else:
      #print(k,v['pfam'].split('.')[0],v['GH'])
      ghs.append(v['GH'])
      continue
  print(set(sorted(unknown)),sorted(list(set(ghs))))
  df = pd.DataFrame.from_dict(pfamdict,orient='index')
  df.to_csv(f'{outdir}/output.csv', index=False)

def parse_GH_fam_prok(infile,outdir): #with prodigal output from interproscan
  # Regular expressions to extract GH family numbers from various signature attributes
  # Pattern 1: "Glycosyl hydrolases family 18" -> family number 18
  gh_pattern1 = re.compile(r"Glycosyl hydrolases family (\d+)", re.IGNORECASE)
  # Pattern 2: "GH18_2" or "GH18" -> family number 18
  gh_pattern2 = re.compile(r"GH(\d+)", re.IGNORECASE)
  # Pattern 3: "Glyco_hydro_18" -> family number 18
  gh_pattern3 = re.compile(r"Glyco_hydro_(\d+)", re.IGNORECASE)
  description={'PF00723':'GH15','PF21331':'GH18','PF21365':'GH31','PF00128':'GH13','PF17801':'GH27','PF16657':'GH13',\
               'PF11790':'GH128','PF06964':'GH51','PF02806':'GH13','PF24793':'GH64','PF01204':'GH37','PF09260':'GH13',\
               'PF11852':'GH13','PF21156':'GH13','PF07821':'GH13','PF21702':'GH13','PF04041':'GH130','PF05691':'GH36',\
               'PF21307':'GH95','PF10435':'GH35','PF09154':'GH13','PF04616':'GH43','PF00933':'GH3','PF13363':'GH35',\
               'PF22848':'GH51', 'PF18085':'GH13', 'PF11941':'GH13','PF11721':'CBM57','PF22847':'not GH', 'PF10672':'not GH', 'PF17137':'GH31',\
               'PF17137':'GH31', 'PF08305':'GH110', 'PF01636':'kinase', 'PF14587':'GH30', 'PF03422':'GH36','PF13364':'GH35', \
               'PF13385':'not GH', 'PF17957':'chitinase', 'PF06439':'chitinase', 'PF13620':'Carboxypeptidase ', 'PF16757':'GH29',\
               'PF22073':'Cep192', 'PF00041':'not GH', 'PF05345':'Dystroglycan','PF21307':'GH95','PF10435':'GH35',\
               'PF09154':'GH13','PF04616':'GH43','PF00933':'GH3','PF01670':'GH12', \
               'PF03659':'GH71','PF00704':'GH18', 'PF00150':'GH5', 'PF17678':'GH92', 'PF03663':'GH76', 'PF03200':'GH63', \
               'PF00722':'GH16', 'PF01074':'GH38', 'PF02015':'GH45','PF16499':'GH27', 'PF01532':'GH47', 'PF26113':'GH16', \
               'PF26113':'GH16', 'PF21104':'GH78', 'PF16483':'GH64', 'PF01915':'GH3', 'PF03639':'GH81','PF17652':'GH81', \
               'PF16923':'GH63', 'PF00251':'GH32', 'PF01301':'GH35', 'PF07748':'GH38', 'PF03632':'GH65', 'PF17137':'GH31', 'PF07971':'GH92',\
               'PF02638':'GH10', 'PF00652':'not GH'}
  def find_GH(tmp):
    family='UNKNOWN' #RESET FAMILY
    #print(tmp)
    combined=' '.join(tmp['combined'])
    match = gh_pattern1.search(combined)
    if match:
      family = match.group(1)
    else:
      match = gh_pattern2.search(combined)
      if match:
        family = match.group(1)
      else:
        match = gh_pattern3.search(combined)
        if match:
          family = match.group(1)
    if family !='UNKNOWN':
      tmp['GH']=f"GH{family}"
    else:
       tmp['GH']=description.get(tmp['pfam'].split('.')[0],'UNKNOWN')
  ####START###
  pfamdict={}
  for n,l in enumerate(open(infile)):
    if 'xref id' in l:
      if n ==0:
        tmp={}
      else:
        find_GH(tmp)
        tmp.pop('combined')
        pfamdict[f"motif_{n}"]=tmp
        #print(tmp['contig'], pfamdict[tmp['contig']])
        tmp={}
      contig = re.search(r'id="([^"]+)"', l)
      tmp['contig']=contig.group(0).split('"')[1].split('_')[0]
      tmp['pfam']='pfam'
      tmp['GH']='GH'
      tmp['combined']=[]
    else:
      tmp['combined'].append(l.strip(' '))
      if 'ac="PF' in l:
        pfam=re.search(r'ac="([^"]+)"', l)
        tmp['pfam']=pfam.group(0).split('"')[1]

  #GET THE LAST ONE
  find_GH(tmp)
  tmp.pop('combined')
  pfamdict[f"motif_{n}"]=tmp
  #print(tmp['contig'], pfamdict[tmp['contig']])
  unknown,ghs=[],[]
  for k,v in pfamdict.items():
    if v['GH']=='UNKNOWN':
      #print(k,v)
      unknown.append(v['pfam'].split('.')[0])
    else:
      #print(k,v['pfam'].split('.')[0],v['GH'])
      ghs.append(v['GH'])
      continue
  print(set(sorted(unknown)),sorted(list(set(ghs))))
  df = pd.DataFrame.from_dict(pfamdict,orient='index')
  df.to_csv(f'{outdir}/output.csv', index=False)
  
def extract_outgroup():
  print('yes')


def main():
  count=0
  #parser = argparse.ArgumentParser(description='rename files of a certain type within the directory to use slurm array later',  usage = 'rename_files.py -i <indir> -o <outdir> --prefix <pre>')
  parser = argparse.ArgumentParser(description="Python script with multiple executable functions")
  subparsers = parser.add_subparsers(dest='command', help='Available commands')
  
  # Common arguments that will be reused
  common_args = argparse.ArgumentParser(add_help=False)
  common_args.add_argument('--infile', help='input philp file',metavar='infile')
  common_args.add_argument('--outfile', help='output fasta file',metavar='outfile')
  common_args.add_argument('--csv', help='input csv file',metavar='csv')
  common_args.add_argument('--genome', help='input fasta file',metavar='genome')
  common_args.add_argument('--indir', help='input directory',metavar='indir')
  common_args.add_argument('--outdir', help='output directory',metavar='outdir')
  common_args.add_argument('--surfix', help='surfix',metavar='surfix')
  common_args.add_argument('--species', help='species',metavar='species')
  
  
  # Add functions
  convert_parser = subparsers.add_parser('parse_GH_fam', parents=[common_args],
                                         help='convert phylip to fasta file', 
                                         usage='./process_xml.py parse_GH_fam --infile <XML file> --outdir <output CSV file>')
  convert_parser.set_defaults(func=parse_GH_fam)
  
  #
  parse_GH_fam_prok_parser = subparsers.add_parser('parse_GH_fam_prok', parents=[common_args],
                                         help='parse_GH_fam_prok_parser', 
                                         usage='./bryophyte_barcoding.py parse_GH_fam_prok_parser --infile <phylip file> --outdir <output fasta file>')
  parse_GH_fam_prok_parser.set_defaults(func=parse_GH_fam_prok)
  
  #  
  #parse arguments
  args = parser.parse_args()

  if not args.command:
    parser.print_help()
    sys.exit(1)
  
  # Prepare common kwargs for the function call by filtering out 'None' ones
  kwargs = {k: v for k, v in vars(args).items() 
              if k in ['infile', 'outfile', 'csv', 'genome','indir','outdir','surfix','species'] and v is not None}
    
  # Call the appropriate function
  args.func(**kwargs)
    

if __name__ == '__main__': 
  main()