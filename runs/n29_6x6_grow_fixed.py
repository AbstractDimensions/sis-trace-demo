import sys, os, math, json, time, base64
sys.path.insert(0,'/tmp/pl')
import pymunk, requests
from PIL import Image, ImageDraw, ImageFont
ROWS=['##.###','#.<<<#','.<<<.#','<<<<>.','<<<.##','##.###']
GW=6; GH=6; L0=6.0; TARGET=5.93383346267692; N=29
SCALE=1.0/math.sqrt(2.0)
ANG={'#':0.0,'>':50.0,'<':-40.0}
CELLS=[]; KIND=[]
for y,row in enumerate(ROWS):
    for x,ch in enumerate(row):
        if ch!='.': CELLS.append((x,y)); KIND.append(ch)
def corners(b,s):
    c,sn=math.cos(b.angle),math.sin(b.angle); x,y=b.position; h=s/2.0
    return [(x+u*c-v*sn, y+u*sn+v*c) for u,v in ((-h,-h),(h,-h),(h,h),(-h,h))]
def norms(b):
    c,sn=math.cos(b.angle),math.sin(b.angle)
    return [(u*c-v*sn,u*sn+v*c) for u,v in ((0,-1),(1,0),(0,1),(-1,0))]
def axisgap(A,B,s):
    ca,cb=corners(A,s),corners(B,s); best=None
    for ax in norms(A)+norms(B):
        va=[p[0]*ax[0]+p[1]*ax[1] for p in ca]; vb=[p[0]*ax[0]+p[1]*ax[1] for p in cb]
        g=max(min(vb)-max(va), min(va)-max(vb))
        if best is None or g>best: best=g
    return best
FONT=None
try:
    import matplotlib
    fp=os.path.join(os.path.dirname(matplotlib.__file__),'mpl-data','fonts','ttf','DejaVuSans.ttf')
    if os.path.exists(fp): FONT=fp
except Exception: pass
def font(sz):
    try: return ImageFont.truetype(FONT,sz) if FONT else ImageFont.load_default()
    except Exception: return ImageFont.load_default()
COL={'#':(74,125,255),'>':(255,180,84),'<':(255,107,157)}
PANEL=540; STRIP=104; SP=74.0
def render(fr):
    im=Image.new('RGB',(PANEL,PANEL+STRIP),(15,17,21)); d=ImageDraw.Draw(im)
    cx=PANEL/2; cy=STRIP+PANEL/2
    def px(p): return (cx+p[0]*SP, cy+p[1]*SP)
    o=px((-GW/2.0,-GH/2.0))
    d.rectangle([o,(o[0]+GW*SP,o[1]+GH*SP)],fill=(23,26,32))
    for k in range(GW+1):
        d.line([px((-GW/2.0+k,-GH/2.0)),px((-GW/2.0+k,GH/2.0))],fill=(74,82,98) if k in (0,GW) else (52,59,72),width=1)
        d.line([px((-GW/2.0,-GH/2.0+k)),px((GW/2.0,-GH/2.0+k))],fill=(74,82,98) if k in (0,GH) else (52,59,72),width=1)
    h=L0/2
    d.rectangle([px((-h,-h)),px((h,h))],outline=(86,212,221),width=2)
    for k,sq in enumerate(fr['sq']):
        base=COL[KIND[k]]; pn=fr['per'][k] if fr['per'] else 0.0
        t=min(1.0,pn/0.02) if pn>0 else 0.0
        col=(int(base[0]+(255-base[0])*t),int(base[1]*(1-t)+80*t),int(base[2]*(1-t)+70*t))
        pts=[px(p) for p in sq]
        d.polygon(pts,fill=(col[0]//4,col[1]//4,col[2]//4),outline=col)
        mx=sum(p[0] for p in pts)/4.0; my=sum(p[1] for p in pts)/4.0
        d.text((mx-6,my-7),str(k+1),font=font(13),fill=(230,235,245))
    d.text((10,5),'n=29  6x6  GROW  box fixed 6.000  %s'%fr['phase'],font=font(15),fill=(216,222,233))
    d.text((10,27),'side %.6f   L_eff %.6f   target %.6f'%(fr['s'],fr['L'],TARGET),font=font(15),fill=(110,231,160))
    df=fr['L']-TARGET
    d.text((10,49),'diff %+.6f (%+.4f%%)   pen %.5f'%(df,100*df/TARGET,fr['pen']),font=font(14),fill=(255,180,84) if df>0 else (255,95,86))
    d.text((10,70),'tilted %d/29   # 0deg   > CW +50deg   < CCW -40deg   3x'%fr['tilt'],font=font(12),fill=(139,149,167))
    d.text((PANEL-84,5),'t=%.2fs'%fr['t'],font=font(13),fill=(139,149,167))
    return im
def run(rate=0.012, dt=1.0/200, soft=1e-3, hard=0.02, cap=50, settle=2.0, every=2):
    tmax=((L0/math.sqrt(N)-SCALE)/rate)*1.5+2.0
    sp=pymunk.Space(); sp.gravity=(0,0); sp.iterations=60
    sp.collision_slop=1e-6; sp.damping=0.05; sp.sleep_time_threshold=float('inf')
    h=L0/2; th=2.0
    for side,pos,size in (('L',(-h-th/2,0),(th,L0+8)),('R',(h+th/2,0),(th,L0+8)),('B',(0,-h-th/2),(L0+8,th)),('T',(0,h+th/2),(L0+8,th))):
        w=pymunk.Body(body_type=pymunk.Body.KINEMATIC); w.position=pos
        q=pymunk.Poly.create_box(w,size); q.friction=0.0; q.elasticity=0.0; sp.add(w,q)
    bodies=[]; shapes=[]; s=SCALE
    for i,c in enumerate(CELLS):
        bd=pymunk.Body(1.0,pymunk.moment_for_box(1.0,(SCALE,SCALE)))
        bd.position=(c[0]+0.5-GW/2.0, c[1]+0.5-GH/2.0)
        bd.angle=ANG[KIND[i]]*math.pi/180.0; bd.angular_velocity=0.0
        q=pymunk.Poly.create_box(bd,(SCALE,SCALE)); q.friction=0.0; q.elasticity=0.0
        sp.add(bd,q); bodies.append(bd); shapes.append(q)
    nb=len(bodies)
    def pen():
        m=0.0; per=[0.0]*nb; reach=s*1.45+0.02
        for i in range(nb):
            pi=bodies[i].position
            for j in range(i+1,nb):
                pj=bodies[j].position
                if abs(pi.x-pj.x)>reach or abs(pi.y-pj.y)>reach: continue
                g=-axisgap(bodies[i],bodies[j],s)
                if g>0:
                    if g>m: m=g
                    if g>per[i]: per[i]=g
                    if g>per[j]: per[j]=g
        hh=L0/2
        for i in range(nb):
            for (px,py) in corners(bodies[i],s):
                o=max(abs(px)-hh,abs(py)-hh)
                if o>0:
                    if o>m: m=o
                    if o>per[i]: per[i]=o
        return m,per
    p0,per0=pen(); frames=[]; t=0.0; Lgood=L0/SCALE; mp=p0; status='timeout'; cp=p0; cper=per0
    def snap(ph,pp,pr):
        ang=[math.degrees(q.angle) for q in bodies]
        tl=len([a for a in ang if abs(((a+45)%90)-45)>1.0])
        frames.append({'phase':ph,'t':t,'s':s,'L':L0/s,'pen':pp,'per':pr,'tilt':tl,'sq':[corners(q,s) for q in bodies]})
    snap('spawn',p0,per0)
    for i in range(int(tmax/dt)):
        s=SCALE+rate*i*dt; hs=s/2.0
        for q in shapes:
            q.unsafe_set_vertices([(-hs,-hs),(hs,-hs),(hs,hs),(-hs,hs)]); sp.reindex_shape(q)
        for bd in bodies:
            bd.moment=s*s/6.0; bd.torque=0.0
        sp.step(dt); t+=dt
        if i%every==0:
            cp,cper=pen()
            if cp>mp: mp=cp
            if cp<=soft: Lgood=L0/s
        if i%cap==0: snap('grow',cp,cper)
        if cp>hard: status='jam'; break
    Lstop=L0/s; sstop=s
    pp,pr=pen(); snap('first contact',pp,pr)
    for i in range(int(settle/dt)):
        sp.step(dt); t+=dt
        if i%cap==0:
            pp,pr=pen(); snap('SETTLE paused',pp,pr)
    pp,pr=pen(); snap('settled',pp,pr)
    ang=[math.degrees(q.angle) for q in bodies]
    eff=[((a+45)%90)-45 for a in ang]
    return {'status':status,'pen_at_spawn':p0,'L_lastgood':Lgood,'L_at_stop':Lstop,'side_final':sstop,
            'max_pen':mp,'pen_after_settle':pp,'angles':ang,'effective_tilt':eff,
            'tilted':len([e for e in eff if abs(e)>1.0]),'frames':frames}
t0=time.time(); r=run()
open('/tmp/f29.log','a').write(json.dumps({k:v for k,v in r.items() if k!='frames'})+chr(10))
ims=[render(f) for f in r['frames']]
ims[0].save('/tmp/n29fix.gif',save_all=True,append_images=ims[1:],duration=100,loop=0,optimize=True)
payload={'n':N,'target':TARGET,'rows':ROWS,'grid':[GW,GH],'mode':'grow_squares','box_fixed':L0,
        'scale':SCALE,'angles_deg':{'#':0,'>':50,'<':-40},'sign_note':'canvas y down; positive = clockwise',
        'nudge':0,'torque':0,'rate':0.012,'playback':'3x','fps':10,'seconds':time.time()-t0,
        'run':{k:v for k,v in r.items() if k!='frames'}}
json.dump(payload,open('/tmp/n29fix.json','w'),indent=1)
T=os.environ.get('GH_TOK','')
H={'Authorization':'Bearer '+T,'Accept':'application/vnd.github+json','User-Agent':'sis'}
B='https://api.github.com/repos/AbstractDimensions/sis-trace-demo'
def rq(m,path,payload=None,tries=5):
    for a in range(tries):
        try:
            rr=requests.request(m,B+path,headers=H,timeout=150,json=payload)
            if rr.status_code in (200,201): return rr.json()
            open('/tmp/f29.log','a').write('%s %d %s'%(path,rr.status_code,rr.text[:80])+chr(10))
        except Exception as e: open('/tmp/f29.log','a').write('%s exc %s'%(path,type(e).__name__)+chr(10))
        time.sleep(3)
    raise RuntimeError(path)
gif=rq('POST','/git/blobs',{'content':base64.b64encode(open('/tmp/n29fix.gif','rb').read()).decode(),'encoding':'base64'})['sha']
scr=rq('POST','/git/blobs',{'content':open('/tmp/sim29fix.py').read(),'encoding':'utf-8'})['sha']
js=rq('POST','/git/blobs',{'content':json.dumps(payload,indent=1),'encoding':'utf-8'})['sha']
head=rq('GET','/git/ref/heads/main')['object']['sha']
bt=rq('GET','/git/commits/'+head)['tree']['sha']
ts=rq('POST','/git/trees',{'base_tree':bt,'tree':[
 {'path':'media/n29_6x6_grow_fixed.gif','mode':'100644','type':'blob','sha':gif},
 {'path':'runs/n29_6x6_grow_fixed.py','mode':'100644','type':'blob','sha':scr},
 {'path':'runs/n29_6x6_fixed_result.json','mode':'100644','type':'blob','sha':js}]})['sha']
msg='run: n=29 corrected rotation signs (> +50, < -40)'+chr(10)+chr(10)+'Previous run gave both signs positive so all CCW pieces ran clockwise.'
cs=rq('POST','/git/commits',{'message':msg,'tree':ts,'parents':[head]})['sha']
for a in range(5):
    try:
        u=requests.patch(B+'/git/refs/heads/main',headers=H,timeout=60,json={'sha':cs,'force':False})
        open('/tmp/f29.log','a').write('ref %d %s'%(u.status_code,cs)+chr(10))
        if u.status_code==200: break
    except Exception as e: open('/tmp/f29.log','a').write('ref exc '+type(e).__name__+chr(10))
    time.sleep(3)
open('/tmp/f29.log','a').write('DONE'+chr(10))
