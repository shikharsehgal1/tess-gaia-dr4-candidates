import sys, time, requests, io, pandas as pd
URL='https://gea.esac.esa.int/tap-server/tap'
def q(adql, tries=12):
    for k in range(tries):
        r=requests.post(URL+'/async',data={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','PHASE':'RUN','QUERY':adql},allow_redirects=False,timeout=120)
        if r.status_code in (303,302,201):
            job=r.headers['Location']
            for _ in range(200):
                ph=requests.get(job+'/phase',timeout=60).text.strip()
                if ph in ('COMPLETED','ERROR','ABORTED'): break
                time.sleep(3)
            if ph=='COMPLETED':
                return pd.read_csv(io.StringIO(requests.get(job+'/results/result',timeout=300).text))
            print('job',ph, requests.get(job+'/error',timeout=60).text[:300]); return None
        print('status',r.status_code,'retry',k,flush=True); time.sleep(10*(k+1))
if __name__=='__main__':
    d=q(sys.argv[1]); print(d.to_string() if d is not None and len(d)<60 else (d.head(30).to_string(), len(d)) if d is not None else None)
