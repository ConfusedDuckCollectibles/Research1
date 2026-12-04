"""Retrieve 18 pinned public response/livetime inputs; verify archive MD5s."""
import concurrent.futures, hashlib, json, pathlib, subprocess, sys
D=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "inputs")
MANIFEST=pathlib.Path(__file__).with_name("icecube-inputs.json")
def fetch(row):
    url=f"https://dataverse.harvard.edu/api/access/datafile/{row['id']}?format=original"
    target=D/row["path"]
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.is_file() and hashlib.md5(target.read_bytes()).hexdigest()==row["md5"]:
        return row["path"]
    b=subprocess.check_output(["curl","--fail","--silent","--show-error","--location","--retry","2","--max-time","45",url])
    assert hashlib.md5(b).hexdigest()==row["md5"],row["path"]
    # The archive original uses whitespace despite its original .csv label.
    target.write_bytes(b)
    return row["path"]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as exe:
    for name in exe.map(fetch,json.loads(MANIFEST.read_text())["files"]):
        print(name)
