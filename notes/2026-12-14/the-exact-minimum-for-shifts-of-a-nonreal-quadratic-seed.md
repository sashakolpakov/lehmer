# The exact minimum for shifts of a nonreal quadratic seed

Let $m\ge2$ and $a^2<4m$ be integers. Take every $n\ge1$, both signs $\epsilon=\pm1$, and every monic noncyclotomic irreducible factor $P$ of

```math
    F_{n,\epsilon}(X)=X^n A(X)+\epsilon A^*(X),\qquad
    A(X)=X^2+aX+m,\quad A^*(X)=1+aX+mX^2.
```

Over this entire family the smallest Mahler measure is $1.722083805739\ldots$, the real root above one of $Y^4-Y^3-Y^2-Y+1$. The unique minimizing polynomial is

```math
                 P_0=X^8+X^6-X^4+X^2+1.
```

The same octic uniquely minimizes the Gram ratio $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$, where $d=\deg P$ and $\Delta_k$ is the Gram determinant of the first $k$ coefficient shifts of $P$. Its exact ratio is $771352118043579/245458229759047$. At the cutoff $R(P)\le(71/40)^2$ the polynomial counting distinct factors by degree is therefore $z^8$. On the list excluding torsion quotients of distinct roots the corresponding polynomial is zero: $P_0$ has opposite roots. At the smaller measure or square-root Gram cutoff $6/5$, both lists are empty. [Gram ratio and its measure lower bound](what-is-finite-in-the-determinant-gap.md)

This gives an explicit positive proportion of the original binary positions. Let $\alpha$ be a root of any such factor. There are at most two exterior conjugates, as proved below, so some conjugate has modulus at least $\sqrt{M(P)}>\sqrt{172/100}$. Its cube has modulus larger than two. At every width $w\ge1$ the positions $0,3,6,\ldots<w$ therefore have all $2^{\lceil w/3\rceil}$ subset sums distinct by the largest differing power. Three is the least universal stride: at the octic itself, $y=\alpha^2$ satisfies $1+y+y^3+y^4=y^2$, giving a collision at stride two and at stride one. The same positions of stride three work at every scalar root of $P$ modulo a prime $p$ whenever $w^d M(P)^w<p$: the norm of any nonzero signed comparison at width $w$ is a nonzero integer of smaller magnitude than $p$. This holds at $w=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ for all sufficiently large primes at each fixed source.

## Locating the two exterior roots

The two roots of $A$ are conjugate and have modulus $s=\sqrt m>1$. The polynomials $`(1+\eta)X^nA+\epsilon A^*`$ with $\eta>0$ have exactly $n$ zeros inside the unit circle by Rouché, since $`|A|=|A^*|`$ there and neither vanishes. Taking $\eta$ to zero gives at least $n$ zeros of $F_{n,\epsilon}$ in the closed unit disk. Thus at most two zeros, counted with multiplicity, are exterior.

For $n\ge5$, every exterior zero is nonreal. To prove this write $A(X)=(X-u)^2+v^2$, where $v^2=(4m-a^2)/4\ge3/4$ by integrality. For $x>1$ and $t=x+x^{-1}$ one has

```math
                  x^4A(x)-A^*(x)=(x^2-1)x^2(A(t)-1).
```

If $A(t)\ge1$, then $`x^5 A(x)>A^*(x)`$. Otherwise $|u-t|<1/2$, whence $u-1/x>x-1/2$ and $`A^*(x)=x^2 A(1/x)\ge x^2(x^2-x+1)`$. Since $A(t)-1\ge-1/4$,

```math
    x^5A(x)-A^*(x)
    \ge (x-1)x^2(3x^2-5x+4)/4>0.
```

Both quadratics are positive on the real line. This proves the claim at positive arguments, and replacing $a$ by $-a$ treats negative arguments. It follows that for $n\ge5$ a noncyclotomic factor, if present, contains exactly one exterior nonreal conjugate pair. It is unique and reciprocal: every other factor is cyclotomic by Kronecker, and reversing the host preserves the factorization up to sign. Its measure is the squared modulus of either exterior root.

The class contains such irreducibles in unbounded degree. At fixed $a,m$ and every $n\ge10$ the next argument produces two exterior roots. An exterior root cannot occur at two different $n$ for a fixed sign, since $A$ and $`A^*`$ have disjoint root sets and $|X|>1$. The measures of all these factors are bounded by the coefficient length $2(1+|a|+m)$ of the unsimplified host, giving only finitely many factors in any bounded degree.

## A finite range for both the degree and the seed

At $1<r<s$ and $|z|=r$, the factor corresponding to a root $\beta$ of $A$ satisfies

```math
   \left|\frac{1-\overline\beta z}{z-\beta}\right|^2
       =1+\frac{(r^2-1)(m-1)}{|z-\beta|^2}
       \le\left(\frac{rs-1}{s-r}\right)^2 .
```

The last ratio decreases with $s$. Multiplying over the two roots gives an upper bound for $`|A^*/A|`$. Whenever this bound is strictly below $r^n$, Rouché gives exactly $n$ zeros inside $r$ and none on its circle. Comparing with the closed unit disk above, all exterior roots then have modulus strictly above $r$.

* Take $r=4/3$. If $m\ge3$, use $s>5/3$ to bound the product by $(11/3)^2<(4/3)^{10}$. If $m=2$, the integer $a$ satisfies $|a|\le2$, so the two roots differ in imaginary part by at least two. At least one distance $|z-\beta|$ is at least one, giving a bound $r$ on its factor. On the other factor use $s>7/5$, giving a bound of $13$. Thus $`|A^*/A|\le52/3<(4/3)^{10}`$. This proves $M(P)>16/9$ for every $n\ge10$.
* If $m\ge9$, then $s\ge3$ at $r=4/3$ gives $(9/5)^2<(4/3)^5$, proving $M(P)>16/9$ already at $n\ge5$.
* If $m\ge64$, take $r=9/5$, $s\ge8$. The product is at most $(67/31)^2<(9/5)^3$. At every $n\ge3$ each noncyclotomic factor therefore has measure greater than $9/5$, whether the exterior roots are real or nonreal.

At $n=1$ the host is a linear cyclotomic times $X^2+cX+1$ with $c\in\mathbb Z$. A noncyclotomic factor here has measure at least $(3+\sqrt5)/2$. At $n=2$ the minus host is $(X^2-1)(X^2+aX+1)$. The plus host is $X^4+aX^3+2mX^2+aX+1$. It is positive on the real line. If reducible it splits as two monic quadratics with no real root, both with positive unit constant and thus cyclotomic. If irreducible its middle coefficient satisfies $2m\le6M(P)$ by the elementary symmetric function formula. Hence $m\le5$ whenever $M(P)\le71/40$.

It remains to check $n=2$ with the plus sign and $2\le m\le5$, then $n=3,4$ with $m\le63$ and $5\le n\le9$ with $m\le8$. Taking $a\ge0$ suffices: substituting $-X$ and multiplying by $(-1)^n$ sends $(a,\epsilon)$ to $(-a,(-1)^n\epsilon)$. This preserves all the measures and Gram ratios.

## Exact finite check

If the roots of $P$ are $\alpha_1,\ldots,\alpha_d$, form $E_P(Z)=\prod_{i<j}(Z-\alpha_i\alpha_j)$. Because at most two roots are exterior, $M(P)$ is the absolute value of a real root of $P$ or $E_P$: take the product of all exterior roots, which is real by conjugation. Conversely the modulus of any such root is at most $M(P)$. Thus a real Sturm count in the two exterior intervals detects exactly which measures exceed a rational threshold greater than one. Equality at either nonintegral rational threshold below is impossible since these products are algebraic integers. The power sums of $E_P$ are $(s_j^2-s_{2j})/2$ in terms of those of $P$, giving the integer polynomial by Newton's identities.

Up to $X\mapsto-X$, the only survivors at $71/40$ are $P_0$ and the two sextics

```math
     X^6+2X^5+2X^4+X^3+2X^2+2X+1,\qquad X^6+X^5-2X^3+X+1 .
```

Both sextics have measure above $173/100$ and Gram ratio above $(71/40)^2$. At $(n,m,a,\epsilon)=(8,2,0,1)$ the exact host is $(X^2+1)P_0$. Writing $Q(Y)=Y^4-Y^3-Y^2-Y+1$ gives $P_0(X)=Q(-X^2)$, so their measures are equal. The trace equation for $Y+Y^{-1}$ is $t^2-t-3=0$, with one root above two and the other in $(-2,2)$. The unique exterior root of $Q$ lies between $172/100$ and $173/100$ by substitution. These comparisons prove the two asserted minima. The verifier uses only integer and rational arithmetic.

```gp
wedge(P)={
  my(d=poldegree(P),N=d*(d-1)/2,S=polsym(P,2*N));
  my(U=vector(N,j,(S[j+1]^2-S[2*j+1])/2),c=vector(N+1));
  c[1]=1;
  for(j=1,N,c[j+1]=-sum(i=1,j,c[j+1-i]*U[i])/j);
  Pol(c)
};
outside(P,t)=polsturm(P,[t,+oo])+polsturm(P,[-oo,-t]);
passes(P,t)={
  my(d=poldegree(P));
  if(vecmax(vector(d+1,i,abs(polcoef(P,i-1))/binomial(d,i-1)))>t,return(0));
  !outside(P,t) && (d<2 || !outside(wedge(P),t))
};
gram(P)={
  my(d=poldegree(P),n=d^2);
  my(G=matrix(n,n,i,j,sum(k=0,d,polcoef(P,k)*polcoef(P,k+abs(i-j)))));
  matdet(G)/matdet(G[1..n-1,1..n-1])
};
{
T=71/40; seen=Map(); survivors=Set([]); cases=0;
for(n=2,9,
  for(m=2,if(n==2,5,if(n<=4,63,8)),
    for(a=0,sqrtint(4*m-1),
      forstep(e=if(n==2,1,-1),1,2,
        F=factor(x^n*(x^2+a*x+m)+e*(1+a*x+m*x^2)); cases++;
        for(j=1,matsize(F)[1],P=F[j,1];
          if(poliscyclo(P)||mapisdefined(seen,P),next);
          mapput(seen,P,1);
          if(passes(P,T),survivors=setunion(survivors,[P])))))));
P0=x^8+x^6-x^4+x^2+1;
P1=x^6+2*x^5+2*x^4+x^3+2*x^2+2*x+1;
P2=x^6+x^5-2*x^3+x+1;
if([cases,#seen,survivors]!=[3138,1851,Set([P0,P1,P2])],error("census"));
if(!passes(P0,173/100)||passes(P1,173/100)||passes(P2,173/100),error("measure"));
if(gram(P0)!=771352118043579/245458229759047||gram(P0)>=T^2,error("octic"));
if(min(gram(P1),gram(P2))<=T^2,error("sextics"));
Q=x^4-x^3-x^2-x+1;
if(subst(Q,x,-x^2)!=P0||x^8*(x^2+2)+1+2*x^2!=(x^2+1)*P0,error("host"));
if(subst(Q,x,172/100)>=0||subst(Q,x,173/100)<=0,error("root interval"));
}
```
