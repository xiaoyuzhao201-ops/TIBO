"""Binary, equal-rate character model on a dated study tree. No reconstruction of DNA."""
from math import exp, expm1, fsum, isclose, isfinite, lgamma, log, tanh
from .ancestry import _order,posterior
from .validate import require


def flip(mu):
    """P(endpoints differ) when the number of flips is Poisson(mu)."""
    return -0.5*expm1(-2*mu)


def kernels(lengths,rate):
    require(isfinite(rate) and rate>0,"rate must be finite and positive")
    require(all(isfinite(t) and t>0 and isfinite(rate*t) for t in lengths.values()),"invalid branch time")
    p={k:flip(rate*t) for k,t in lengths.items()}
    require(all(0<x<=0.5 for x in p.values()),"invalid branch time")
    return {k:[[1-x,x],[x,1-x]] for k,x in p.items()}


def chronogram(matrix,ages,scenario):
    require(scenario in ("age154","age247"),"unknown time scenario")
    durations={}
    for key,children in matrix.children.items():
        require(key in ages and ages[key]["status"]=="exact","missing exact calibration")
        y=float(ages[key][scenario])
        require(isfinite(y) and y>=0,"age domain")
        for child in children:
            require(child in ages and ages[child]["status"]=="exact","missing exact calibration")
            z=float(ages[child][scenario])
            require(isfinite(z) and z>=0,"age domain")
            dt=y-z
            require(isfinite(dt) and dt>0,"positive duration required")
            durations[child]=dt
    return durations


def objective(children,root,obs,lengths,prior):
    """Scaled binary likelihood. A wholly unconstrained subtree has message (1,1)."""
    order=_order(children,root,())
    require(set(lengths)==set(order)-{root} and all(isfinite(t) and t>0 for t in lengths.values()),
            "incomplete time tree")
    require(set(obs.values())=={0,1} and all(k in order and not children.get(k) for k in obs),
            "fit requires two observed terminal classes")
    require(len(prior)==2 and all(0<=v<=1 for v in prior)
            and isclose(fsum(prior),1,rel_tol=0,abs_tol=1e-12),"invalid prior")
    keep=set(obs)
    active=[]
    for k in reversed(order):
        sub=[y for y in children.get(k,()) if y in keep]
        if sub:
            keep.add(k)
            active.append((k,[(y,lengths[y]) for y in sub]))
    leaves={k:(1-v,v) for k,v in obs.items()}
    def evaluate(log_rate):
        rate=exp(log_rate)
        values=leaves.copy()
        log_scale=0.0
        for node,sub in active:
            # Sum log messages within a multifurcation before normalising. At the root
            # apply even a degenerate prior before scaling, so a small tail is not erased.
            x=y=0.0
            for child,t in sub:
                p=flip(rate*t)
                a,b=values[child]
                x+=log((1-p)*a+p*b)
                y+=log(p*a+(1-p)*b)
            if node==root:
                x=x+log(prior[0]) if prior[0] else float("-inf")
                y=y+log(prior[1]) if prior[1] else float("-inf")
            norm=max(x,y)
            values[node]=(exp(x-norm),exp(y-norm))
            log_scale+=norm
        return log_scale+log(fsum(values[root]))
    return evaluate,keep-{root}


def fit_rate(score,lengths):
    """Declared finite log grid with separate refinements of all visible peaks."""
    lo=log(1e-8/max(lengths.values()))
    hi=log(30/min(lengths.values()))
    grid=[lo+(hi-lo)*i/160 for i in range(161)]
    ll=[score(x) for x in grid]
    optima=[(ll[0],lo),(ll[-1],hi)]
    for i in range(1,len(grid)-1):
        if not (ll[i]>ll[i-1] and ll[i]>=ll[i+1]):
            continue
        a,b=grid[i-1],grid[i+1]
        for _ in range(55):
            u,v=a+(b-a)/3,b-(b-a)/3
            if score(u)<score(v):
                a=u
            else:
                b=v
        midpoint=(a+b)/2
        optima.append((score(midpoint),midpoint))
    best,x=max(optima)
    require(isfinite(best),"no finite rate fit")
    require(best>max(ll[0],ll[-1])+1e-7,"optimum indistinguishable from rate boundary")
    return dict(rate=exp(x),log_likelihood=best,grid_low=exp(lo),grid_high=exp(hi),
                peak_candidates=len(optima)-2,log_likelihood_low=ll[0],log_likelihood_high=ll[-1])


def conditional_counts(mu,a,b,limit):
    """Coefficient k is P(k gains | endpoints a,b). Residual mass is intentionally omitted."""
    p=flip(mu)
    denom=p if a!=b else 1-p
    # Each up minus each down equals b-a. With k up, N=2k+a-b.
    return [0.0 if (n:=2*k+a-b)<0 else exp(n*log(mu)-mu-lgamma(n+1))/denom for k in range(limit+1)]


def multiply(f,g,limit):
    return [fsum(f[i]*g[k-i] for i in range(k+1)) for k in range(limit+1)]


def origin_distribution(children,root,post,lengths,rate,included,limit=8):
    """Conditional law of the total number of entries. Count selected edges only."""
    require(type(limit) is int and 0<=limit<=100,"invalid gain count limit")
    require(included<=lengths.keys(),"unknown edge mask")
    unit=[1.0]+[0.0]*limit
    terms={}
    for x in reversed(_order(children,root,())):
        for a in range(2):
            poly=unit
            for y in children.get(x,()):
                joint=post["edges"][y]["joint"][a]
                mass=fsum(joint)
                if not mass:
                    continue
                msg=[0.0]*(limit+1)
                for b,p in enumerate(joint):
                    if not p:
                        continue
                    factor=terms[y,b]
                    if y in included:
                        law=conditional_counts(rate*lengths[y],a,b,limit)
                        factor=multiply(law,factor,limit)
                    for k,v in enumerate(factor):
                        msg[k]+=p/mass*v
                poly=multiply(poly,msg,limit)
            terms[x,a]=poly
        for y in children.get(x,()):
            for b in range(2):
                del terms[y,b]
    weights=[fsum(post["nodes"][root][a]*terms[root,a][k] for a in range(2)) for k in range(limit+1)]
    require(-1e-10<=1-fsum(weights)<=1,"mass error")
    return dict(probabilities=weights,above_limit=max(0,1-fsum(weights)))


def analyze(children,root,data,lengths,prior,limit=8):
    score,informed=objective(children,root,data,lengths,prior)
    fit=fit_rate(score,lengths)
    rate=fit["rate"]
    post=posterior(children,root,data,[0,1],prior,kernels(lengths,rate))
    require(isclose(post["log_likelihood"],fit["log_likelihood"],abs_tol=1e-8),
            "pruning likelihood implementations disagree")
    for k,edge in post["edges"].items():
        mu=rate*lengths[k]
        even,odd=mu*tanh(mu),mu/tanh(mu)
        joint=edge["joint"]
        switches=(joint[0][0]+joint[1][1])*even+(joint[0][1]+joint[1][0])*odd
        diff=joint[0][1]-joint[1][0]
        edge.update(duration=lengths[k],informed=k in informed,
               endpoint_gain=joint[0][1],endpoint_loss=joint[1][0],
               mean_gains=(switches+diff)/2,mean_losses=(switches-diff)/2)
    def summary(keep):
        aggregate={f:fsum(post["edges"][k][f] for k in keep)
                   for f in ("mean_gains","mean_losses","endpoint_gain","endpoint_loss")}
        distance=fsum(lengths[k] for k in keep)
        # For a common symmetric rate, the likelihood score at an interior optimum must vanish.
        residual=aggregate["mean_gains"]+aggregate["mean_losses"]-rate*distance
        require(abs(residual)<2e-5*max(1.0,rate*distance),"rate derivative check")
        return dict(branch_count=len(keep),duration=distance,score_residual=residual,
                    gains=origin_distribution(children,root,post,lengths,rate,keep,limit),**aggregate)
    return dict(fit=fit,prior=prior,root=root,observed_tips=sorted(data),positive=sum(data.values()),
                surveyed_paths=summary(informed),full=summary(set(lengths)),**post)


def execute(model,matrix,ages):
    obs=matrix.coding(model["field"],model["scope"],[0,1])
    lengths=chronogram(matrix,ages,model["clock"])
    result=analyze(matrix.children,matrix.root,obs,lengths,model["prior"])
    return dict(model=model["id"],method=model["method"],clock=model["clock"],matrix=model["matrix"],
                states=model["states"],field=model["field"],scope=model["scope"],**result)


def summaries(result):
    for scope in ("surveyed_paths","full"):
        x=result[scope]
        yield dict(model=result["model"],paths=scope,clock=result["clock"],sample_policy=result["scope"],
                   prior_marine=result["prior"][1],observed=len(result["observed_tips"]),
                   branches=x["branch_count"],duration_Myr=x["duration"],rate_per_Myr=result["fit"]["rate"],
                   log_likelihood=result["log_likelihood"],root_marine=result["nodes"][result["root"]][1],
                   mean_gains=x["mean_gains"],mean_losses=x["mean_losses"],endpoint_gains=x["endpoint_gain"],
                   endpoint_losses=x["endpoint_loss"],**{"P"+str(j):p for j,p in enumerate(x["gains"]["probabilities"])},
                   above8=x["gains"]["above_limit"],derivative_check=x["score_residual"])
