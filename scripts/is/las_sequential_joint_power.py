"""Hypothetical sequential LAS replication design; no observed patient data."""
import csv, itertools, math, pathlib
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import norm

Z = norm.ppf(.975)
def power(mu_e, mu_u, se_e, se_u, rho, conservative):
    sd = math.sqrt(se_e**2+se_u**2-2*rho*se_e*se_u)
    cutoff = Z*(se_e+se_u if conservative else sd)
    lo = (Z*se_e-mu_e)/se_e
    def integrand(x):
        return math.exp(-x*x/2)/math.sqrt(2*math.pi)*ndtr((mu_e-mu_u+(se_e-rho*se_u)*x-cutoff)/(se_u*math.sqrt(1-rho*rho)))
    pa = ndtr(-lo)
    pb = ndtr((mu_e-mu_u-cutoff)/sd)
    joint, err = quad(integrand, lo, math.inf, epsabs=1e-12, epsrel=1e-10)
    assert err<1e-8 and max(0,pa+pb-1)-1e-10<=joint<=min(pa,pb)+1e-10
    return pa,pb,joint

def main():
    out = pathlib.Path('joint_power_output');out.mkdir(exist_ok=True)
    rows=[]
    for a,e,u,r,c in itertools.product((.25,.5,.75,1),(.04,.06,.08,.10,.12,.16),(.02,.04,.06,.08,.10),(-.5,0,.5),(False,True)):
        pa,pb,j=power(.3582*a,0,e,u,r,c)
        rows.append(dict(attenuation=a,se_eas=e,se_eur=u,rho=r,rule='upper_bound' if c else 'known_covariance',power_A=pa,power_B_marginal=pb,power_both=j,power_B_given_A=j/pa))
    assert len(rows)==720
    pairs={ (x['attenuation'],x['se_eas'],x['se_eur'],x['rho'],x['rule']):x for x in rows}
    for x in rows:
        if x['rule']=='upper_bound':
            y=pairs[(x['attenuation'],x['se_eas'],x['se_eur'],x['rho'],'known_covariance')]
            assert x['power_both']<=y['power_both']+1e-10
    for r in (-.5,0,.5):
        for c in (False,True):
            pa,pb,j=power(0,0,.08,.04,r,c)
            assert abs(pa-.025)<1e-12 and pb<=.025+1e-12 and j<=.025+1e-12
    with (out/'joint_power.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    print('720 scenarios; joint Frechet bounds, conservative ordering, six complete-null checks PASS')
    for a in (.25,.5,.75,1):
        for c in ('known_covariance','upper_bound'):
            x=pairs[(a,.08,.04,0,c)]
            print(a,c,*(round(x[k],6) for k in ('power_A','power_B_marginal','power_both','power_B_given_A')))
    for a in (.25,.5,.75,1):
        for c in ('known_covariance','upper_bound'):
            s=[x for x in rows if x['attenuation']==a and x['rho']==0 and x['rule']==c and x['power_both']>=.8]
            print('grid >=80%',a,c,len(s),'of 30')
if __name__=='__main__':main()
