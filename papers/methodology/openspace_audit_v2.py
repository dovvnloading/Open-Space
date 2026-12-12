#!/usr/bin/env python3
"""Read-only Open-Space manuscript audit of eight deposited files at a pinned commit.
Usage: python openspace_audit_v2.py /path/to/Open-Space [--output audit.json]
       python openspace_audit_v2.py --self-test
Standard library only. Does not import project analysis code or fetch original observations.
"""
import argparse, csv, hashlib, io, json, math, re, statistics, subprocess
from collections import Counter, defaultdict
from pathlib import Path

REV = '38f8a49f3fb08262461101d014bac4594fb84db1'
BLOBS = {
    'README.md': '14fa4dedf38c31fa78690101b96f74045a2a8e86',
    'results/nicer-magnetar-microbursts/catalog-clock/windows.csv': '0d4e703553eac3535400773c0a5a0c64a4443302',
    'results/smgps-image-astrometry/headers.csv': '5dc33be8f798a738cf52325165d9e168da04ab99',
    'results/smgps-image-astrometry/coordinates.csv': 'de0dfe06bedf5717114c369e8d40013d279b16cf',
    'results/holdout.json': '4ecdc32b16d66fdcd0c3b3e51e63955f903cb798',
    'results/template-residuals.json': '8b34c075f22eb2d42323e8db91801437b6f04090',
    'results/gaia-fpr-quasar-lenses/evidence/secondary/known_recovery_either_aperture.csv': 'dd3801b9776d004a12dc71723f8837357d0dd045',
    'results/gaia-fpr-quasar-lenses/evidence/secondary/unique_science_configurations.csv': '5931bff102fdf498ca886a234ccea8afdf081cd3',
}
PATHS = tuple(BLOBS)
IDS = tuple(f'G{i:02d}' for i in range(1,9))
D = math.pi/180

def require(condition, message):
    if not condition:
        raise ValueError(message)

def check_equal(got, expected, label):
    require(got == expected, f'{label}: expected {expected!r}, got {got!r}')

def read_blob(root, path):
    data = subprocess.check_output(['git','-C',str(root),'show',f'{REV}:{path}'])
    digest = hashlib.sha1(f'blob {len(data)}\0'.encode('ascii') + data).hexdigest()
    check_equal(digest, BLOBS[path], f'Git blob identity: {path}')
    return data.decode('utf-8')

def read_rows(s):
    rows = list(csv.DictReader(io.StringIO(s)))
    require(all(None not in row and None not in row.values() for row in rows), 'Malformed CSV row')
    return rows

def unique(rows, key, label):
    keys = [key(r) for r in rows]
    require(len(keys)==len(set(keys)), f'Duplicate {label}')
    return set(keys)

def truth(r,k):
    require(r[k] in ('True','False'), f'Invalid boolean {k}')
    return r[k]=='True'

def catalog(s):
    section = s.split('## All results by topic',1)[1]
    return dict(Counter(m.group(1) for line in section.splitlines() if line.startswith('- ')
                if (m:=re.search(r'\*(Measured|Candidate|Prediction|Correction|Null result)\*',line))))

def paired_stats(rows):
    pairs=[(int(r['narrow_literal']),int(r['narrow_plus69'])) for r in rows]
    require(all(a>=0 and b>=0 for a,b in pairs),'Negative photon count')
    return dict(n=len(pairs),wins=sum(b>a for a,b in pairs),ties=sum(b==a for a,b in pairs),
                losses=sum(b<a for a,b in pairs),literal=sum(a for a,b in pairs),shifted=sum(b for a,b in pairs))

def nicer(rows):
    unique(rows,lambda r:(r['obsid'],r['number']),'NICER observation-burst key')
    offsets=('narrow_minus69','narrow_literal','narrow_plus69','narrow_plus138')
    pairs=[r for r in rows if r['narrow_literal']!='' and r['narrow_plus69']!='']
    grouped=defaultdict(list)
    for r in pairs:
        grouped[r['obsid']].append(int(r['narrow_plus69'])-int(r['narrow_literal']))
    four=[r for r in rows if all(r[k]!='' for k in offsets)]
    return dict(rows=len(rows),observations=len({r['obsid'] for r in rows}),paired=paired_stats(pairs),
        excluding_SGR_1935_2154=paired_stats([r for r in pairs if r['source']!='SGR 1935+2154']),
        paired_observations=len(grouped),positive_observation_medians=sum(statistics.median(x)>0 for x in grouped.values()),
        all_four_offsets=len(four),four_sums={k:sum(int(r[k]) for r in four) for k in offsets})

def vec(a,b): return (math.cos(b)*math.cos(a),math.cos(b)*math.sin(a),math.sin(b))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def separation(a,b):
    cross=(a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
    return math.atan2(math.hypot(*cross),dot(a,b))/D

def geometry(row):
    f=lambda k:float(row[k])
    require((row['CTYPE1'],row['CTYPE2'])==('GLON-SIN','GLAT-SIN') and f('CROTA1')==f('CROTA2')==0,'Unsupported WCS')
    nx,ny=f('nx'),f('ny')
    require(nx==f('NAXIS1') and ny==f('NAXIS2') and nx>0 and ny>0,'Invalid image size')
    a,b=f('CRVAL1')*D,f('CRVAL2')*D
    origin=vec(a,b); east=(-math.sin(a),math.cos(a),0); north=(-math.sin(b)*math.cos(a),-math.sin(b)*math.sin(a),math.cos(b))
    dx,dy=(nx+1)/2-f('CRPIX1'),(ny+1)/2-f('CRPIX2')
    u,v=dx*f('CDELT1')*D,dy*f('CDELT2')*D
    require(u*u+v*v<1,'Center outside supported SIN domain')
    z=math.sqrt(1-u*u-v*v)
    native=tuple(z*p+u*e+v*n for p,e,n in zip(origin,east,north))
    listed=vec(f('listed_l')*D,f('listed_b')*D)
    require(dot(origin,listed)>0,'Listed point on far side of SIN projection')
    px=f('CRPIX1')+dot(east,listed)/D/f('CDELT1'); py=f('CRPIX2')+dot(north,listed)/D/f('CDELT2')
    inside=0.5<=px<=nx+0.5 and 0.5<=py<=ny+0.5
    reflected=vec((f('CRVAL1')-dx*f('CDELT1'))*D,(f('CRVAL2')+dy*f('CDELT2'))*D)
    return native,px,py,inside,separation(native,listed)*60,separation(reflected,listed)*3600

def meerkat(headers,coords):
    check_equal(unique(headers,lambda r:r['filename'],'header filenames'),unique(coords,lambda r:r['filename'],'coordinate filenames'),'WCS file roster')
    lookup={r['filename']:r for r in coords}
    offsets=[]; models=[]; center_errors=[]; sep_errors=[]; pixel_errors=[]; model_errors=[]; mismatches=0; outside=0
    for r in headers:
        native,x,y,inside,arc,model=geometry(r)
        row=lookup[r['filename']]; outside+=not inside; mismatches+=int(inside)!=int(row['listed_inside'])
        offsets.append(arc); models.append(model)
        center_errors.append(separation(native,vec(float(row['native_l'])*D,float(row['native_b'])*D))*3600)
        sep_errors.append(abs(arc-float(row['offset_arcmin'])))
        pixel_errors.append(max(abs(x-float(row['listed_x_fits'])),abs(y-float(row['listed_y_fits']))))
        model_errors.append(abs(model-float(row['model_residual_arcsec'])))
    require(max(center_errors)<2.6e-5 and max(sep_errors)<5.1e-6 and max(pixel_errors)<5.1e-4 and max(model_errors)<5.1e-6,'Coordinate table exceeds rounding allowance')
    check_equal(mismatches,0,'Inside/outside mismatches')
    return dict(rows=len(headers),outside=outside,median_arcmin=statistics.median(offsets),max_arcmin=max(offsets),beyond_5_arcmin=sum(v>5 for v in offsets),max_model_residual_arcsec=max(models),max_center_error_arcsec=max(center_errors),max_separation_error_arcmin=max(sep_errors),max_pixel_error=max(pixel_errors),max_model_error_arcsec=max(model_errors),inside_mismatches=mismatches)

def sdss(hold,template):
    observations=hold['observations']; unique(observations,lambda r:r['observation_id'],'SDSS observation IDs')
    raw=[]
    for o in observations:
        m=[x for x in o['measurements'] if x['id'] in IDS]
        check_equal(unique(m,lambda r:r['id'],'predictions within object'),set(IDS),'Prediction grid')
        raw.extend((o,x) for x in m)
    labels=('hit','miss','unsearchable')
    def outcomes(get):
        c=Counter(get(m) for _,m in raw)
        require(set(c).issubset(labels),'Unknown holdout outcome')
        return dict(c)
    # Compare both masks on each observation/prediction pair, including lost coverage.
    joint=Counter((m['primary']['outcome'],m['strict_mask']['outcome']) for _,m in raw)
    transitions={a:{b:joint[a,b] for b in labels} for a in labels}
    by=[]; primary_hits={}
    for k in IDS:
        sel=[(o,m) for o,m in raw if m['id']==k]
        hits=[(o,m) for o,m in sel if m['primary']['outcome']=='hit']
        primary_hits.update({(k,o['observation_id']):(o,m) for o,m in hits})
        by.append(dict(id=k,hits=len(hits),covered=sum(m['primary']['outcome']!='unsearchable' for o,m in sel),visits=len({o['visit'] for o,m in hits})))
    res=[(k,r) for k in IDS for r in template['measurements'][k]]
    keys=unique(res,lambda x:(x[0],x[1]['observation_id']),'residual keys')
    check_equal(keys,set(primary_hits),'One-to-one residual/primary join')
    key=('G03','sdss-6498-56565-0049')
    require(key in primary_hits, "SDSS worked example is missing from the baseline hits")
    o,m=primary_hits[key]
    residual=next(r for k,r in res if (k,r['observation_id'])==key)
    check_equal(residual['observed_core_contrast'],m['primary']['flux_contrast'],'SDSS example contrast')
    example=dict(prediction_id=m['id'],observation_id=o['observation_id'],source_sha256=o['source_sha256'],
                 primary=m['primary']['outcome'],score=m['primary']['score'],core_or_mask=m['primary']['core_or_mask'],
                 strict=m['strict_mask']['outcome'],residual_search=residual['residual_search'])
    return dict(observations=len(observations),visits=len({o['visit'] for o in observations}),pairs=len(raw),
                primary=outcomes(lambda m:m['primary']['outcome']),minus=outcomes(lambda m:m['shifted']['-1200']['outcome']),
                plus=outcomes(lambda m:m['shifted']['1200']['outcome']),strict=outcomes(lambda m:m['strict_mask']['outcome']),
                by_prediction=by,recurring=sum(r['hits']>=3 and r['visits']>=2 for r in by),
                residual_outcomes=dict(Counter(r['residual_search'] for k,r in res)),
                residual_same_sign=sum(r['observed_core_contrast']*r['model_core_contrast']>0 for k,r in res),
                primary_to_strict=transitions,worked_example=example)

def gaia(bench,configs):
    unique(bench,lambda r:r['name'],'known-lens names'); unique(configs,lambda r:r['dr3_images'],'Gaia configurations')
    stages=('in_eligible_parent','passed_gaia','passed_light_and_model','passed_with_quasar_anchor')
    for r in bench:
        flags=[truth(r,k) for k in stages]
        require(all(a>=b for a,b in zip(flags,flags[1:])),'Non-nested benchmark stages')
    return dict(benchmark=len(bench),eligible=sum(truth(r,stages[0]) for r in bench),gaia=sum(truth(r,stages[1]) for r in bench),light_model=sum(truth(r,stages[2]) for r in bench),anchor=sum(truth(r,stages[3]) for r in bench),configurations=len(configs),imaging=dict(Counter(r['imaging_status'] for r in configs)),light_model_all=sum(truth(r,'two_band_light_and_geometry') for r in configs),anchored=sum(truth(r,'anchored_light_and_geometry') for r in configs),unlisted_anchored=sum(truth(r,'anchored_light_and_geometry') and not truth(r,'prior') for r in configs))

def run(root):
    s=[read_blob(root,k) for k in PATHS]
    c=catalog(s[0]); n=nicer(read_rows(s[1])); m=meerkat(read_rows(s[2]),read_rows(s[3])); d=sdss(json.loads(s[4]),json.loads(s[5])); g=gaia(read_rows(s[6]),read_rows(s[7]))
    check_equal(c,dict(Measured=107,Correction=27,Candidate=46,Prediction=20,**{'Null result':49}),'Catalog')
    check_equal(n,dict(rows=1132,observations=159,paired=dict(n=944,wins=843,ties=1,losses=100,literal=115351,shifted=274146),excluding_SGR_1935_2154=dict(n=146,wins=145,ties=0,losses=1,literal=809,shifted=8258),paired_observations=121,positive_observation_medians=120,all_four_offsets=783,four_sums=dict(narrow_minus69=111312,narrow_literal=110282,narrow_plus69=252152,narrow_plus138=102009)),'NICER')
    check_equal((m['rows'],m['outside'],m['beyond_5_arcmin'],round(m['median_arcmin'],3),round(m['max_arcmin'],3),round(m['max_model_residual_arcsec'],5)),(693,649,673,88.776,179.976,0.02545),'MeerKAT')
    check_equal((d['observations'],d['visits'],d['pairs'],d['primary'],d['minus'],d['plus'],d['recurring'],d['residual_outcomes'],d['residual_same_sign']),(24,3,192,dict(hit=65,miss=108,unsearchable=19),dict(miss=172,unsearchable=20),dict(miss=175,unsearchable=17),7,dict(miss=65),65),'SDSS')
    check_equal(d['primary_to_strict'],dict(hit=dict(hit=10,miss=0,unsearchable=55),
                                           miss=dict(hit=0,miss=35,unsearchable=73),
                                           unsearchable=dict(hit=0,miss=0,unsearchable=19)),'SDSS mask transitions')
    e=d['worked_example']
    check_equal((e['primary'],round(e['score'],2),e['core_or_mask'],e['strict'],e['residual_search']),
                ('hit',8.31,[0,0,0],'unsearchable','miss'),'SDSS worked example')
    check_equal(g,dict(benchmark=364,eligible=235,gaia=31,light_model=2,anchor=2,configurations=675,imaging=dict(no_robust_extended_light=344,inconclusive=242,unavailable=80,extended_light=9),light_model_all=7,anchored=5,unlisted_anchored=1),'Gaia')
    return dict(status='passed',scope='pinned deposited-data audit, not original observation reduction',revision=REV,git_blobs=BLOBS,catalog=c,catalog_total=sum(c.values()),nicer=n,meerkat=m,sdss=d,gaia=g)

def self_test():
    # Known analytic geometry; sign-reflected longitude makes a listed center fall outside.
    h=dict(CTYPE1='GLON-SIN',CTYPE2='GLAT-SIN',CROTA1='0',CROTA2='0',nx='3',ny='3',NAXIS1='3',NAXIS2='3',CRPIX1='2',CRPIX2='2',CRVAL1='120',CRVAL2='0',CDELT1='-0.1',CDELT2='0.1',listed_l='120',listed_b='0')
    _,x,y,inside,dist,model=geometry(h)
    require(inside and abs(x-2)<1e-10 and abs(y-2)<1e-10 and abs(dist)<1e-10 and abs(model)<1e-10,'center fixture')
    h['listed_l']='121'; require(not geometry(h)[3],'outside fixture')
    check_equal(paired_stats([dict(narrow_literal='0',narrow_plus69='2'),dict(narrow_literal='4',narrow_plus69='4'),dict(narrow_literal='3',narrow_plus69='0')]),dict(n=3,wins=1,ties=1,losses=1,literal=7,shifted=6),'paired fixture')
    try:
        unique([{'x':1},{'x':1}],lambda r:r['x'],'test duplicate')
    except ValueError: pass
    else: raise ValueError('Duplicate negative control failed')
    try:
        gaia([dict(name='x',in_eligible_parent='False',passed_gaia='True',passed_light_and_model='False',passed_with_quasar_anchor='False')],[])
    except ValueError: pass
    else: raise ValueError('Stage-order negative control failed')
    print('Self-test passed: geometry, outside flag, paired outcomes, duplicate and stage-order negative controls. No real archive data tested by this mode.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path,nargs='?'); parser.add_argument('--output',type=Path); parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test: self_test()
    else:
        if args.repo is None: parser.error('repo is required unless --self-test is specified')
        result=json.dumps(run(args.repo),indent=2)+'\n'
        if args.output: args.output.write_text(result,encoding='utf-8')
        print(result,end='')
