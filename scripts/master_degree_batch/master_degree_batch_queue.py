"""Generate review packets from verified public-engine metadata; never infer science PASS."""
import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

def sha(task):
    return hashlib.sha256(json.dumps(task,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def build(manifest, registry, ledger=None):
    tasks=manifest['tasks']
    if manifest['scope']!='masters-non-is' or manifest['schema_version']!=1:
        raise ValueError('unexpected project scope or schema')
    topics={t['key'] for t in manifest['tracks']}
    if 'is' in topics or len(topics)!=len(manifest['tracks']):
        raise ValueError('duplicate or out-of-scope topic')
    reg={t['id']:t for t in registry['tasks']}
    if len(reg)!=len(registry['tasks']):
        raise ValueError('duplicate engine ID')
    evidence_rows=defaultdict(list)
    for r in (ledger or {}).get('results',[]):
        if isinstance(r,dict) and 'id' in r:
            evidence_rows[r['id']].append(r)
    seen=set(); states={}; rows=[]; groups=defaultdict(list)
    for t in tasks:
        tid=t['id']; deps=t['dependencies']
        if tid in seen or t['topic'] not in topics or not set(deps)<=seen:
            raise ValueError('duplicate, cross-scope, cyclic or unordered task')
        seen.add(tid)
        if t['kind']=='public_engine':
            if deps or t['engine_id'] not in reg:
                raise ValueError('invalid engine mapping')
            expected=reg[t['engine_id']]; records=evidence_rows[t['engine_id']]
            if not records:
                status='pending_engine'; detail='No engine result available'
            elif len(records)!=1:
                status='hold'; detail='Duplicate engine results'
            else:
                r=records[0]; cp=r.get('checkpoints',{})
                tier='public_metadata' if expected['kind']=='geo' else 'bibliographic_metadata'
                identity=(r.get('task_sha256')==sha(expected) and r.get('source')==expected['source'] and r.get('kind')==expected['kind'])
                passes=cp.get('CP01',{}).get('status')=='passed' and (expected['kind']!='geo' or cp.get('CP02',{}).get('status')=='passed')
                if identity and passes and r.get('status')=='completed' and r.get('evidence_tier')==tier:
                    status='metadata_verified'; detail='Public record identity only; full methods and science still unreviewed'
                else:
                    status='hold'; detail='Nonmatching, incomplete, blocked or failed engine evidence'
        elif t['kind']=='scientific_work':
            if t.get('requires_review') is not True or not deps:
                raise ValueError('scientific stage requires explicit review and dependencies')
            if all(states[d]=='metadata_verified' for d in deps):
                status='review_ready'; detail='Methods/design review packet only; NOT permission to execute scientific analysis'
            else:
                status='waiting_gate'; detail='Requires accepted prerequisite evidence; no scientific PASS inferred'
        else: raise ValueError('unknown task kind')
        states[tid]=status
        row={**t,'queue_status':status,'queue_detail':detail}
        rows.append(row);groups[t['topic']].append(row)
    summary={'scope':manifest['scope'],'scientific_status':'HOLD','total_tasks':len(rows),'queue_status_counts':dict(Counter(states.values())),'ready_engine_ids':[r['engine_id'] for r in rows if r['queue_status']=='pending_engine'],'review_packets':[r for r in rows if r['queue_status']=='review_ready'],'topics':{k:dict(Counter(r['queue_status'] for r in v)) for k,v in groups.items()},'tasks':rows}
    return summary

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--manifest',required=True)
    p.add_argument('--registry',required=True)
    p.add_argument('--ledger')
    p.add_argument('--out',required=True)
    a=p.parse_args()
    s=build(read(a.manifest),read(a.registry),read(a.ledger) if a.ledger else None)
    out=Path(a.out);out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(s,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    print(json.dumps({k:s[k] for k in ('total_tasks','queue_status_counts','scientific_status','topics')},ensure_ascii=False))
if __name__=='__main__': main()

