#!/home/um43/python3

'''
Usage: python3 positive.py
 This script retrives from uniprot the positive dataset for the analysis
 - First part: function for the url extraction of each entry found by the input url
 - Second Part: filtering the json for the characteristic necessary ad information we whant to extract and save
 - Third part: information saved in a tsv file format and fasta file format
'''

import requests
from requests.adapters import HTTPAdapter, Retry
import json
import re

retries = Retry(total=5, backoff_factor=0.25, status_forcelist=[500, 502, 503, 504])
session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=retries))
#1
#to get correct link for each entry
def get_next_link(headers):
    if "Link" in headers:
        re_next_link = re.compile(r'<(.+)>; rel="next"')
        match = re_next_link.match(headers["Link"])
        if match:
            return match.group(1)

def get_batch(batch_url):
    while batch_url:
        response = session.get(batch_url)
        response.raise_for_status()
        total = response.headers["x-total-results"]
        yield response, total
        batch_url = get_next_link(response.headers)

batch_size = 500
url="https://rest.uniprot.org/uniprotkb/search?format=json&query=%28%28ft_signal_exp%3A*%29+AND+%28reviewed%3Atrue%29+AND+%28taxonomy_id%3A2759%29+AND+%28fragment%3Afalse%29+AND+%28length%3A%5B40+TO+*%5D%29+AND+%28existence%3A1%29%29&size=500"
#2
#to filter and extract the correct informations
def extract_fields_pos(entry):
    sequence_data = entry.get("sequence", {})
    features = entry.get("features", [])
    sp_length_valid=False
    exp_SP_evidences = False

    for f in entry.get("features", []):
            if f.get("type") == "Signal":
                for e in f.get("evidences", []):
                    if e.get("evidenceCode") == "ECO:0000269":
                        exp_sp = True
                        break
    
                loc = f.get("location", {})
                start_val = loc.get("start", {}).get("value")
                end_val = loc.get("end", {}).get("value")
    
                if (
                    isinstance(start_val, int)
                    and isinstance(end_val, int)
                    and (end_val - start_val + 1) >= 14
                ):
                    sp_length_valid = True
                    cleavage_site = end_val
    
                break 
    if not exp_sp or not sp_length_valid or cleavage_site is None:
            return None
    

    #If everything pass:
    return (entry["primaryAccession"], entry["organism"]["scientificName"], entry["organism"]["lineage"][1], entry["sequence"]["length"], cleavage_site, sequence_data.get("value"))

output_pos_tsv='output_positive_labeled.tsv'
output_pos_fasta='output_positive.fasta'
#3
#collect everything in a tsv and fasta
def get_dataset(search_url, extract_function, output_pos_tsv, output_pos_fasta):

    filtered_json = []
    n_total, n_filtered = 0, 0
    for batch, total in get_batch(search_url):
        batch_json = json.loads(batch.text)
        for entry in batch_json["results"]:
            n_total += 1
            if extract_function(entry) != None:
              filtered_json.append(extract_function(entry))
    n_filtered=len(filtered_json)
    print(n_total, n_filtered)

    with open(output_pos_tsv, "w") as ofs:
        for entry in filtered_json:
            ofs.write(str(entry[0]))
            ofs.write('\t')
            ofs.write(str(entry[1]))
            ofs.write('\t')
            ofs.write(str(entry[2]))
            ofs.write('\t')
            ofs.write(str(entry[3]))
            ofs.write('\t')
            ofs.write(str(entry[4]))
            ofs.write('\t')
            ofs.write(1)
            ofs.write('\n')
        ofs.close
    with open(output_pos_fasta, 'w') as fast:
        for entry in filtered_json:
            fast.write('>'+str(entry[0])+'\n')
            fast.write(str(entry[5])+'\n')
        fast.close

get_dataset(url, extract_fields_pos, output_pos_tsv, output_pos_fasta)

