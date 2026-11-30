"""Recover the 2026-10-27 iNat source without silently changing snapshots.
Prefer exact object versions. If necessary, use the date-stamped official archive,
with full census/moment replay and explicit provenance if gzip encoding differs.
Raw records stay on ephemeral CI, never in artifacts."""
import csv,gzip,hashlib,io,json,shutil,tarfile
from pathlib import Path
from botocore.exceptions import ClientError
import scan_fullworld_2025_iNat_plant_macro_grid_v369 as original
import scan_world_railstatus_cross_taxa as cross
import scan_world_railstatus_disturbance_traits as dist
import scan_world_railstatus_butterfly_edge_annual as annual

BUCKET=original.S3
ARCHIVE='metadata/inaturalist-open-data-20261027.tar.gz'
KEYS={'taxa.csv.gz':(original.TAXA_ETAG,original.TAXA_BYTES),'observations.csv.gz':(original.OBS_ETAG,original.OBS_BYTES)}

def resolve_version(client,key,etag,size):
    h=client.head_object(Bucket=BUCKET,Key=key)
    if h['ETag'].strip('"')==etag and h['ContentLength']==size:
        return h.get('VersionId','current')
    try:
        for page in client.get_paginator('list_object_versions').paginate(Bucket=BUCKET,Prefix=key,PaginationConfig={'MaxItems':100}):
            for v in page.get('Versions',[]):
                if v['Key']==key and v['ETag'].strip('"')==etag and v['Size']==size:
                    return v['VersionId']
    except ClientError as exc:
        print(json.dumps({'version_list_error':key,'code':exc.response['Error']['Code']}),flush=True)
    return None

def archive_extract(client,work):
    # Official dated archive only. Never use latest.tar.gz as an exact replay.
    work.mkdir(parents=True,exist_ok=True)
    try:h=client.head_object(Bucket=BUCKET,Key=ARCHIVE)
    except ClientError as exc:
        raise RuntimeError('Historical archive not accessible: '+ARCHIVE+' '+exc.response['Error']['Code']) from exc
    meta={'mode':'dated_archive','key':ARCHIVE,'etag':h['ETag'],'bytes':h['ContentLength'],'last_modified':h['LastModified'].isoformat(),'members':{}}
    print(json.dumps({'historical_archive':meta}),flush=True)
    if shutil.disk_usage(work).free < original.OBS_BYTES+5_000_000_000:
        raise RuntimeError('Insufficient ephemeral disk to extract observation metadata')
    response=client.get_object(Bucket=BUCKET,Key=ARCHIVE,IfMatch=h['ETag'])
    body=response['Body']
    try:
        with tarfile.open(fileobj=body,mode='r|gz',bufsize=1024*1024) as tar:
            for member in tar:
                name=Path(member.name).name
                key=name if name in KEYS else name+'.gz' if name+'.gz' in KEYS else None
                if not member.isfile() or key is None:continue
                if key in meta['members']:raise ValueError('Duplicate selected archive member')
                print(json.dumps({'extracting':member.name,'member_bytes':member.size}),flush=True)
                src=tar.extractfile(member)
                sha=hashlib.sha256();n=0;out=work/key
                with out.open('wb') as f:
                    writer=f if name.endswith('.gz') else gzip.GzipFile(fileobj=f,mode='wb',compresslevel=1,mtime=0)
                    try:
                        while (buf:=src.read(8*1024*1024)):
                            sha.update(buf);n+=len(buf);writer.write(buf)
                    finally:
                        if writer is not f:writer.close()
                        src.close()
                if n!=member.size:raise ValueError('Truncated historical archive member')
                meta['members'][key]={'archive_member':member.name,'archive_member_bytes':n,'archive_member_sha256':sha.hexdigest(),'local_gzip_bytes':out.stat().st_size,'original_gzip_encoding':name.endswith('.gz')}
                if len(meta['members'])==len(KEYS):break
    finally:body.close()
    if set(meta['members'])!=set(KEYS):raise RuntimeError('Dated archive lacks required members')
    expected={"observations.csv.gz":(33573892556,"155a0dc6646661020f2bd4770b77545adbef1a84df6846e2f38a4fe2bfcbcd4e"),"taxa.csv.gz":(192205683,"6391efe2ef91c18dbe16e48ace75954c55dde6c8ce3f807f60c57578e86a58b2")}
    if meta["etag"].strip('"')!="c7001b0a7766bd93f9128f542edb0243-71" or meta["bytes"]!=36704646167:raise ValueError("Historical archive identity changed")
    for key,(size,digest) in expected.items():
        v=meta["members"][key]
        if (v["archive_member_bytes"],v["archive_member_sha256"])!=(size,digest):raise ValueError("Historical member digest mismatch: "+key)
    return meta

def install(client,work):
    versions={key:resolve_version(client,key,etag,size) for key,(etag,size) in KEYS.items()}
    if all(v is not None for v in versions.values()):
        meta={'mode':'exact_object_versions','versions':versions}
        def opened(c,key,etag,expected_bytes):
            args={'Bucket':BUCKET,'Key':key,'IfMatch':'"'+etag+'"'}
            if versions[key]!='current':args['VersionId']=versions[key]
            resp=c.get_object(**args)
            if resp['ContentLength']!=expected_bytes:raise ValueError('Wrong object length')
            return wrap(resp['Body'])
    else:
        meta=archive_extract(client,work)
        def opened(c,key,etag,expected_bytes):
            return wrap((work/key).open('rb'))
        for mod in (cross,dist,annual):
            for key,sym in [('taxa.csv.gz','TAXA_BYTES'),('observations.csv.gz','OBS_BYTES')]:
                if hasattr(mod,sym):setattr(mod,sym,(work/key).stat().st_size)
    for mod in (cross,dist,annual):mod.open_original_source=opened
    print(json.dumps({'recovered_source':meta}),flush=True)
    return meta

def wrap(body):
    raw=original.HashReader(body)
    stream=io.TextIOWrapper(gzip.GzipFile(fileobj=raw),encoding='utf-8',newline='',errors='strict')
    return csv.DictReader(stream,delimiter='\t',quoting=csv.QUOTE_NONE),raw,stream
