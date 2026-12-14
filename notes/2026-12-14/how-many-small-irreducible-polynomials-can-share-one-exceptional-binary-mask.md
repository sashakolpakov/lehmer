# How many small irreducible polynomials can share one exceptional binary mask?

Fix any monic polynomial $g\in\mathbb F_\ell[X]$ of degree $d\ge1$ at a prime $\ell$. For $0\le h<\tfrac12\ln\ell$ let $L_{\ell,h}(d)$ be the greatest positive integer $N$ satisfying

```math
                   N(\ln\ell-2h)\le\ln(\ell N d).                  \tag{1}
```

There are at most $L_{\ell,h}(d)$ distinct monic irreducible polynomials over $\mathbb Z$ reducing to $g$ and having log Mahler measure at most $h$. This count is deterministic for each individual reduction and allows arbitrarily large coefficients. At fixed $\ell,h$, the bound is at most $(\ln d+\ln\ln d+O_{\ell,h}(1))/(\ln\ell-2h)$ in growing degrees.

To prove it, take $N$ such polynomials $P_i$ and put $W=\prod_iP_i$. For $i\ne j$ the integer resultant is nonzero, and is divisible by $\ell^d$ since $P_j=P_i+\ell U$ for an integral $U$. The discriminant product formula gives $`|\mathop{\mathrm{disc}}W|\ge\ell^{dN(N-1)}`$, using $`|\mathop{\mathrm{disc}}P_i|\ge1`$. Hadamard's inequality on the Vandermonde matrix gives $`|\mathop{\mathrm{disc}}W|\le(dN)^{dN}M(W)^{2(dN-1)}`$. Hence, more precisely,

```math
       (N-1)\ln\ell\le\ln(Nd)+
                   2(1-1/(Nd))\sum_{i=1}^N\ln M(P_i).
```

This implies (1). The asymptotic bound follows by first obtaining $N=O_{\ell,h}(\ln(2d))$ in (1), and then substituting this estimate into $\ln N$.

## A finite test for signings of any fixed support

Fix the absolute coefficient mask of a monic signed polynomial with constant one and let $B$ be its reduction over $\mathbb F_2$. Choose $s$ independent sign positions, or sign pairs if a reciprocal signing is required. Their column polynomials $v_i$ are the individual $X^j$ or the paired $X^j+X^{D-j}$ in degree $D$, with a central site counted once. For every monic nonconstant divisor $g$ of $B$ compute

```math
       r(g)=\mathop{\mathrm{rank}}_{\mathbb F_2}
                  \{v_1,\ldots,v_s\bmod g\}.
```

For any prescribed set $J$ of possible marked degrees and fixed $h<\tfrac12\ln2$, the fraction of signings having any monic irreducible factor of degree in $J$ and measure at most $e^h$ is at most

```math
         \sum_{g\mid B,\ \deg g\in J,\ \deg g>0}
                    L_{2,h}(\deg g)\,2^{-r(g)} .                     \tag{2}
```

The divisors in (2) are monic and can include repeated factors. For an integral candidate $P$ reducing to $g$, the reductions of the columns modulo $P$ have rational rank at least $r(g)$, as those remainders have an odd minor of that order. Fix the signs outside such an independent set. At most one assignment to the remaining signs can make the full polynomial zero modulo $P$. Summing over the candidates counted in (1) proves (2). If $B$ is irreducible, all its integral signings are irreducible, and the count of exceptional signings is directly at most $L_{2,h}(D)$.

## An actual small Salem signing among $2^{105}$ choices

Set $A=X^3-X-1$, $`A^*=1-X^2-X^3`$, and

```math
   F=\frac{X^{210}A-A^*}{X-1}
     =X^{212}+X^{211}-\sum_{j=3}^{209}X^j+X+1 .
```

Its binary reduction is irreducible. Its trace polynomial of degree $106$ has exactly $105$ roots in $(-2,2)$, while $F(1)=-203$ and $F(4/3)>0$. Thus this is an actual Salem signing of measure strictly below $4/3$. Signs on the same mask can be chosen in $2^{105}$ reciprocal ways, and every resulting polynomial is irreducible. For $h=\ln(4/3)$, (1) requires $(9/8)^N\le 424N$. At $N=90$ the opposite strict inequality holds and $(9/8)^N/N$ increases thereafter. Thus at most **89 signings** have measure at most $4/3$, including the displayed one. Every other signing retains at least $a/10$ at any original marked width $a$ since $(4/3)^4>3$. [All-width selection and transfer](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers)

```gp
a=x^3-x-1; f=(x^210*a-(1-x^2-x^3))/(x-1);
if(f!=x^212+x^211-sum(j=3,209,x^j)+x+1,error("coefficients"));
if(!polisirreducible(f*Mod(1,2)),error("binary irreducibility"));
s0=2; s1=x; q=polcoef(f,106);
for(j=1,106,q+=polcoef(f,106+j)*s1; y=x*s1-s0; s0=s1; s1=y);
if(polsturm(q,[-2,2])!=105 || subst(f,x,1)!=-203,error("signature"));
if(subst(f,x,4/3)<=0 || 9^90<=424*90*8^90,error("margin"));
```

## When a single unit supplies many lifts

Let $K=\mathbb Q(\alpha)$, where $\alpha$ is a nontorsion unit of degree $d$. Suppose distinct conjugates of $\alpha$ have nontorsion ratios. Let $N$ be the number of roots of unity of $\ell$-power order in $K$, counting one. The $N$ numbers $\zeta\alpha$ all have distinct minimal polynomials of degree $d$ and the same Mahler measure. Indeed if two images of $\zeta\alpha$ coincide then the corresponding images of $\alpha$ have torsion ratio, so they coincide and determine the same embedding of $K$. Likewise an embedding carrying $\zeta\alpha$ to $\xi\alpha$ must fix $\alpha$ and hence all of $K$. Every $\ell$-power root of unity reduces to one in characteristic $\ell$. Taking the labelled products over the embeddings shows that all these polynomials have the same reduction. The discriminant inequality therefore gives

```math
          \ln M(\alpha)\ge
          \frac{(N-1)\ln\ell-\ln(Nd)}{2N(1-1/(Nd))}
                  \qquad (Nd>1).
```

For fixed $\ell$ this gives $\liminf\ln M(\alpha)\ge\tfrac12\ln\ell$ whenever $N/\ln(2d)\to\infty$. A field with a real embedding contains just the real roots of unity, so this particular source of many lifts does not settle the Salem case.

The bounds limit how many candidates can survive on one binary mask and quantify the sign patterns that can realize each of them. They do not determine which signing occurs for an arbitrary input.
