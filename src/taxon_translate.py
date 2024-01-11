from Bio import Entrez, SeqIO
import json

#I use the path-help email here as this is incase we spam it or break something due to requests they have someone to contact

def accession2taxid(acc: str, db="assembly") -> str:
    Entrez.email = 'path-help@sanger.ac.uk'
    try:
        handle = Entrez.esearch(db=db, term=acc)
        record = Entrez.read(handle)
        gi = record["IdList"][0]
        handle = Entrez.esummary(db=db, id=gi, retmode="json")
        result = json.load(handle)["result"]
        taxid = result[gi]["taxid"]
        return str(taxid)
    except:
        return str(acc)

def taxonid2taxonname(taxon=str):
    Entrez.email = 'path-help@sanger.ac.uk'
    try:
        handle = Entrez.efetch(db="taxonomy", id=taxon)
        result = Entrez.read(handle)
        taxname = result[0]["ScientificName"]
        return str(taxname)
    except:
        return str(taxon)