# A full weighted subset bound on an interval below the golden ratio

Take a real radix $1.546\le\beta\le1.568$, a finite set $J$ of integer exponents, and any real target $y$. Then

```math
  \sum_{I\subseteq J:\ \sum_{j\in I}\beta^j=y}
                        (501/1000)^{|I|}\le1.                         \tag{1}
```

The empty sum attains equality. Equivalently, choosing each site independently with probability $501/1501$ makes the empty sum a heaviest endpoint at every width. The whole mask qualifies, including at any algebraic unit with a positive real conjugate in this interval and at prime marks preserving the binary equality partition. A separate largest-digit argument gives the threshold odds $1/2$ for every radix at least the golden ratio $\varphi$. The interval in (1) lies strictly below $\varphi$; the remaining interval up to $\varphi$ is open here. [Weighted masks and prime transfer](../2026-12-13/the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md)

There is a distinction between keeping one multiplier and imposing only a lower bound on consecutive ratios. For the latter class, the golden ratio is the **exact** cutoff for the uniform full-mask bound at odds $1/2$, even when all but two consecutive ratios equal $\varphi$. The proof below also explains why a decreasing function of the residual target cannot extend the original argument.

## A finite certificate valid between parameter endpoints

Put $z=501/1000$. Normalize the target by the largest available power. For descending consecutive sites, skipping or using the first site sends the normalized target $t$ to $\beta t$ or $\beta(t-1)$, with weights $1$ and $z$. It suffices to find a function $f:\mathbb R\to[0,1]$ with $f(0)=1$ and

```math
               f(t)\ge f(\beta t)+z f(\beta(t-1)).                  \tag{2}
```

Induction from the empty list bounds the fiber by $f(t)$, and deleting sites only decreases the sum. Translation of the exponent set rescales the target. The same induction applies when consecutive ratios vary within any one of the parameter cells certified below.

Split the claimed interval into the 22 closed cells $[j/1000,(j+1)/1000]$, $1546\le j\le1567$. For each cell $[b,B]$ the certificate uses $f(t)=w_i/2^{24}$ on $i/m\le t<(i+1)/m$, where $m$ is the mesh denominator and $0\le i<N=\lceil mb/(b-1)\rceil$. Outside these intervals set $f=0$ and use index $N$ for that value. Negative targets have two negative successors. For $t\ge N/m$ both successors are at least $t$, since $t\ge b/(b-1)\ge\beta/(\beta-1)$.

The verification uses only rational and integer arithmetic. For an input bin $a$ and two possible output bins $i,k$, set $x=m\beta t$. Below $a=m$ the second child is absent. For the other input bins, the simultaneous conditions are

```math
 a\beta\le x<(a+1)\beta,\qquad i\le x\lt i+1,\qquad
               m\beta+k\le x\lt m\beta+k+1 .
```

The three lower endpoints must each be strictly smaller than each of the three upper endpoints. These linear inequalities leave an interval in $\beta$, determined exactly by rational comparisons. A possible pair at an endpoint of $[b,B]$ also occurs in its interior. At that endpoint increase $x$ slightly within all the strict upper bounds, then vary $\beta$ slightly while retaining all inequalities. This justifies testing whether the parameter intersection has positive length. Output indices at least $N$ are combined after this test.

Starting with $w_0=2^{24}$ and zero elsewhere, raise $w_a$ to at least $w_i+\lceil501w_k/1000\rceil$ for each feasible pair. The following verifier constructs and checks the resulting integer tables. The 22 cells have 32,887 input bins and 133,513 feasible bin constraints after identical pairs are combined. Every table stabilizes within 989 iterations, has maximum $2^{24}$ and satisfies (2). These are exact inequalities on the whole closed parameter cells. [Reproducible verifier](verify_full_weighted_real_interval.py)

## One fixed selection of sites at smaller radices

Write $\beta=e^h$, with $0<h\le\ln(1.568/1.546)$. Put $t=\lceil\ln(1.546)/h\rceil$. Then $1.546\le\beta^t\le1.568$, so (1) applies to the single selection $0,t,2t,\ldots$ from the original $a$ sites. This gives at least $(1.501)^{\lceil a/t\rceil}$ endpoints on that selection: the total weight is $(1.501)^{\lceil a/t\rceil}$ and each endpoint has weight at most one. As $h$ tends to zero, the guaranteed fraction $1/t$ is asymptotic to $h/\ln(1.546)$. By comparison, letting the positions vary between representations retains the full exponential rate $h$ with much sparser summands for a Salem number. [Counts with a minimum spacing in each representation](how-far-apart-the-summands-of-a-salem-collision-can-be.md)

## A signed Salem example inside the interval

Take $P(X)=X^6-X^5-X^4+X^3-X^2-X+1$. This irreducible polynomial has trace polynomial $Q(T)=T^3-T^2-4T+3$, whose three real roots lie in $(-2,-1)$, $(0,1)$ and $(2,3)$ by their endpoint signs. The exterior real root of $P$ lies in $(1.556,1.557)$, again by rational sign tests. Thus (1) applies to a genuine signed collision. For example

```math
  x=1099511627807,\qquad
  p=P(x)=1766847065075667867792050253565661890869647294376322571722377314789735329 .
```

Here $p$ is prime, $\lceil\log_2 p\rceil=241$, the order of $x$ is at least 241, and the original short width is seven. For any signed word $G$ on these sites, $|G(x)|\le\sum_{j=0}^6x^j<2p$. If $G(x)\equiv0\pmod p$ its integer reading is therefore $0$ or $\pm P(x)$. Comparison with these signed polynomials is injective because a nonzero integer polynomial with coefficients of magnitude at most two on these sites cannot vanish at $x>3$. Thus the nonzero relations are precisely $\pm P$, and the native weighted bound applies directly to this prime input.

```gp
P=x^6-x^5-x^4+x^3-x^2-x+1;
if(!polisirreducible(P),error("degree"));
if(subst(P,x,1556/1000)*subst(P,x,1557/1000)>=0,error("root interval"));
w=1099511627807; p=subst(P,x,w);
if(!isprime(p)||logint(p,2)+1!=241,error("prime input"));
if(sum(j=1,240,Mod(w,p)^j==1)||sum(j=0,6,w^j)>=2*p,error("width"));
```

## The optimal cutoff when ratios may vary

Let $v_1<\cdots<v_n$ be positive with $v_{i+1}/v_i\ge\varphi$. For a representation of $y>0$ with largest occupied site $v_i$, the finite geometric bound puts

```math
                     (1-1/\varphi)y\lt v_i\le y .
```

The ratio of endpoints of this half-open interval is $\varphi^2$, so it contains at most two possible largest sites. Removing that site and inducting with odds $1/2$ proves the full weighted bound at every target.

Conversely fix $1<b<\varphi$. Take a finite descending golden tail $1,\varphi^{-1},\varphi^{-2},\ldots$ and two larger sites $s,s+1$, where $s=\sum_{j=1}^{m}\varphi^{-j}=\varphi(1-\varphi^{-m})\ge b$. The two exceptional increasing ratios are $s$ and $1+1/s$. The latter exceeds $\varphi$, and both can be made arbitrarily close to it. The tail represents one at each size $1,\ldots,L$ when it is sufficiently long. Start with the singleton and replace the smallest term by the next two smaller golden powers repeatedly.

At target $s+1$, the singleton and the sets obtained by adjoining $s$ to those $L$ tail representations have total weight $1-2^{-(L+1)}$. The further representation consisting of $1$ and all $m$ terms defining $s$ has weight $2^{-(m+1)}$. It omits both of the new larger sites. Taking $L>m$ gives a strict violation on a finite list. This proves optimality under the lower-ratio hypothesis.

For a **single** $1<\beta<\varphi$, a nonincreasing majorant on the nonnegative target axis already fails at odds $1/2$. Evaluating (2) at $1$ and $\beta$ gives

```math
 f(1)\ge f(\beta^2)+\tfrac12 f(\beta(\beta-1))+\tfrac12 f(0)
       \ge f(\beta^2)+f(1).
```

Here $\beta(\beta-1)<1$. But $\beta^2<\beta/(\beta-1)$, so a finite initial sum of $1,\beta^{-1},\ldots$ exceeds $\beta^2$. At its attainable target $t$, recurrence (2) forces $f(t)>0$, and monotonicity would force $f(\beta^2)>0$. The nonmonotone tables in (1) retain information lost under this monotonicity constraint. The existence of a fixed positive fraction at every original prime and multiplier remains open.
