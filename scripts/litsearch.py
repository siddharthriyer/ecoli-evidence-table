import urllib.request, urllib.parse, json, time, sys
GENES=[("yhiI","b3487"),("yggC","b2928"),("yieE","b3712"),("yegI","b2070"),
       ("ymjC","b4525"),("yjdC","b4135"),("frwC","b3949"),("yeeL","b4497"),
       ("yidF","b3674"),("ykgH","b0310"),("yhcE","b4569"),("yciW","b1287"),("ymfI","b1143")]
BASE="https://www.ebi.ac.uk/europepmc/webservices/rest/search"
def q(query,n=6):
    u=BASE+"?"+urllib.parse.urlencode({"query":query,"format":"json","pageSize":n})
    r=urllib.request.Request(u,headers={"User-Agent":"research-script"})
    return json.load(urllib.request.urlopen(r,timeout=40))
out={}
for g,b in GENES:
    rec={}
    for label,query in (("gene",f'"{g}" AND "coli"'),("locus",f'"{b}" AND "coli"')):
        try:
            d=q(query)
            rec[label]={"n":int(d["hitCount"]),
                        "top":[{"y":x.get("pubYear"),"t":x.get("title","")[:160],
                                "id":x.get("pmid") or x.get("id"),"j":x.get("journalTitle","")[:40]}
                               for x in d["resultList"]["result"]]}
        except Exception as e:
            rec[label]={"n":-1,"top":[{"y":"ERR","t":str(e)[:80],"id":"","j":""}]}
    out[g]=rec
    print(f'{g:7s} {b:7s} gene={rec["gene"]["n"]:<6d} locus={rec["locus"]["n"]}',flush=True)
    for x in rec["gene"]["top"][:3]:
        print(f'          {x["y"]}  {x["t"][:105]}',flush=True)
json.dump(out,open("data/litsearch.json","w"),indent=1)
print("DONE",flush=True)
