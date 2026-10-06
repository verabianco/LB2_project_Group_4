#!/home/um43/python3

'''
 This script retrives from uniprot the negative dataset for the analysis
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
#to get the correct links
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
url='https://rest.uniprot.org/uniprotkb/search?format=json&query=%28%28reviewed%3Atrue%29+AND+%28taxonomy_id%3A2759%29+AND+%28fragment%3Afalse%29+AND+%28existence%3A1%29+AND+%28length%3A%5B40+TO+*%5D%29+AND+%28%28cc_scl_term_exp%3ASL-0091%29+OR+%28cc_scl_term_exp%3ASL-0191%29+OR+%28cc_scl_term_exp%3ASL-0173%29+OR+%28cc_scl_term_exp%3ASL-0209%29+OR+%28cc_scl_term_exp%3ASL-0204%29+OR+%28cc_scl_term_exp%3ASL-0039%29%29%29&size=500'
#2
#filter and extract whanted informations
def extract_fields_neg(entry):
    label=False
    subLoc=['Cytosol', 'Cell membrane', 'Nucleus', 'Mitochondrion', 'Plastid', 'Peroxisome']

    organism = entry.get("organism", {})
    lineage = organism.get("lineage", [])
    sequence = entry.get("sequence", {})
    length = sequence.get("length", 0)
    feat=entry.get('features', []) 
    for f in  feat:
        if f['type']=='Signal': 
            return None
    for f in feat:
        if f['type']=='Transmembrane':
            if f['location']['start']['value']<=90:
                label=True
                break

    comments=entry.get('comments',[])
    for com in comments:
                    if com['commentType']=='SUBCELLULAR LOCALIZATION':
                        for loc in com['subcellularLocalizations']:
                            if loc['location']['value'] not in subLoc:
                                    return None

    return (entry["primaryAccession"], entry["organism"]["scientificName"], lineage[1], length, label, entry["sequence"]["value"])


output_neg_tsv='output_negative.tsv'
output_neg_fasta='output_negative.fasta'
#3
#save information and construct the dataset
def get_dataset(search_url, extract_function, output_neg_tsv, output_neg_fasta):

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

    with open(output_neg_tsv, "w") as ofs:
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
            ofs.write('\n')
        ofs.close
    with open(output_neg_fasta, 'w') as fast:
        for entry in filtered_json:
            fast.write('>'+str(entry[0])+'\n')
            fast.write(str(entry[5])+'\n')
        fast.close

get_dataset(url, extract_fields_neg, output_neg_tsv, output_neg_fasta)
