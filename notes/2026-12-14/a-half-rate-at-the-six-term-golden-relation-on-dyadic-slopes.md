# A half-rate at the six-term golden relation on dyadic slopes

Put $A(X)=X^2-X-1$, $`A^*(X)=1-X-X^2`$. Let $q$ be a power of two, $r$ a positive odd integer, and $q\ge64r$. Then

```math
       f(T)=T^q A(T^r)+A^*(T^r)
           =T^{q+2r}-T^{q+r}-T^q-T^{2r}-T^r+1                       \tag{1}
```

is irreducible over $\mathbb Q$ and $M(f)>8/5$. At every root $\alpha$ and every width $j$, take the first $r$ positions in each block of $2r$ consecutive powers, starting with exponent zero. These give at least $j/2$ original positions on which **all** binary subset sums are distinct. The same bound holds at the original finite-prime width whenever (1) is a relation on that prefix. The result allows both $r$ and $q/r$ to grow. The outer zeros of the leading row consist of the single golden number $\varphi=(1+\sqrt5)/2$.

## A large irreducible factor over the 2-adic field

More generally, take a fixed monic integral $A$ of degree $w\ge1$ with $|A(0)|=1$, and write $`A^*=X^w A(1/X)`$. Assume $`A\equiv A^*\pmod2`$, $A(1)$ odd and $`\gcd(A,A^*)=1`$. For $q=2^k$ the reduction of $`T^q A(T^r)+A^*(T^r)`$ is $(T-1)^q A(T^r)$, with coprime factors over $\mathbb F_2$. Hensel lifting separates a monic factor $B$ of degree $q$ reducing to $(T-1)^q$. Its complement has odd value at $1$. The value of the whole section at $1$ is $2A(1)$, of valuation one, so $B(T+1)$ is Eisenstein over $\mathbb Z_2$. Thus the section has a degree-$`q`$ irreducible factor over $\mathbb Q_2$. Any rational irreducible factor omitting it has degree at most $wr$. [Hensel factorization, Theorem 1](https://mathstats.uncg.edu/sites/pauli/publications/milstead-pauli-sinclair_computing-splitting-fields-of-local-fields.pdf#page=2)

For sufficiently large $q/r$, every rational factor of degree at most $wr$ is cyclotomic. In fact the section is monic with unit constant term. Its roots $z$ satisfy $|z|^r\le C_A$ for a fixed $C_A>1$: at large $|X|$ the ratio $`|A^*(X)/A(X)|`$ is bounded, whereas the section requires it to equal $|X|^{q/r}$ for $X=z^r$. Write $d,H$ for the degree and logarithmic Mahler measure of a nontorsion factor, and $L=\sum |[X^i]A|$. The integer norm of $A(z^r)$ is nonzero by coprimality. At exterior conjugates $`|A(z^r)|\,|z|^{q-wr}\le L`$, while $|A(z^r)|\le L$ at the others. Hence $(q-wr)H\le d\ln L$. The quadratic capacity bound gives $1\le(6+10d\ln(C_A)/r)H$. At $d\le wr$ these contradict one another as $q/r\to\infty$. Consequently at most one rational irreducible factor, counted with multiplicity, can be noncyclotomic. An exterior zero of $A$ guarantees that such a factor exists for large $q/r$ by Rouché on the branches of $z^r=X$. [Quadratic capacity bound](../../research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md) · [Uniform root localization on the branches](exterior-roots-forced-at-each-factor-of-a-rational-edge-section.md#removing-the-exterior-roots-of-the-edge-polynomial)

For the golden pair one can take $C_A=L=3$. If $u=|z|^r\ge3$, the ratio is at most $(u^2+u+1)/(u^2-u-1)\le13/5<u^{q/r}$. At $d\le2r$ the two inequalities would require $`q/r-2\le2\ln3\,(6+20\ln3)<62`$, using $\ln3<1.1$. This excludes such a nontorsion factor throughout $q\ge64r$.

The golden polynomial has no cyclotomic factors when $4\mid q$ and $\gcd(r,q)=1$. If $T=\zeta$ were a root of unity, set $\beta=\zeta^r$ and $\gamma=\zeta^q$. The row equation gives $\gamma\ne1$ and

```math
                       \frac{\gamma+1}{\gamma-1}=\beta-\beta^{-1}.
```

For $n=\mathop{\rm ord}(\gamma)$ take an embedding sending $\gamma$ to $e^{2\pi i/n}$. The right side has modulus at most two, so $|\cot(\pi/n)|\le2$ and $n\le6$. Here $\tan(\pi/7)<1/2$ follows from $\pi<22/7$, $\sin t\le t$ and $\cos t\ge1-t^2/2$. The left side is $1+2/(\gamma-1)$ and is integral. For $n=3,5$ the norm of $1-\gamma$ in $\mathbb Q(\gamma)$ is the odd prime $n$, which rules out both. At $n=2,4,6$ the identity forces the order of $\beta$ to be, respectively, in $`\{1,2\}`$, equal to $12$, or in $`\{3,6\}`$, by the corresponding sine values. Since $r,q$ are coprime, the order of $\zeta$ is the least common multiple of the two orders, whose 2-part is at most four. Then $\zeta^q$ has odd order, a contradiction. This proves irreducibility in (1).

## A numerical lower bound at every width

On the circle $|X-\varphi|=1/100$ we have $|A(X)|>1/50$, $`|A^*(X)|<6`$ and $|X|>8/5$. On each of the $r$ holomorphic branches $z^r=X$, the perturbation $`z^{-q}A^*(X)`$ has modulus at most $6(8/5)^{-64}<1/50$. By Rouché, one zero lies on each branch inside the disk. The product of the moduli of these $r$ exterior roots exceeds $8/5$, giving the stated Mahler bound.

For $s=\ln M(f)$ let $t=\sqrt{1-e^{-2s}}$ and $I(s)=((1+t)\ln(1+t)+(1-t)\ln(1-t))/2$. The maximum probability of a binary sum with independent fair digits at a root is at most $e^{-jI(s)}$. Now $I$ increases and $I(\ln(8/5))>\ln2/2$: the first seven terms of $\sum_{u\ge1}(39/64)^u/(2u(2u-1))$ exceed $347/1000>\ln2/2$. This proves the half-rate in ordinary support and the corresponding bound $2^{-j/2}$ on the largest atom. [Maximum binary atom](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The half-rate also holds for a fixed selection of positions. Put $R=q/r$ and $\omega=e^{2\pi i/r}$. For $|v|\le2$ the equation

```math
                     A(X)+v X^{-R}A^*(X)=0
```

has exactly one simple root $X(v)$ in $|X-\varphi|<1/100$. Here $X^{-R}$ uses the principal logarithm, and the preceding Rouché estimate still holds with $12(8/5)^{-64}<1/50$. The implicit function theorem gives an analytic root on a neighborhood of the closed parameter disk, with $X(0)=\varphi$. The analytic logarithm $L(v)=\ln(X(v)/\varphi)$ there has modulus at most $(1/100)/(\varphi-1/100)<1/150$ and zero constant term. Cauchy's estimate on the radius-two circle gives $\sum_{m\ge1}|[v^m]L|<1/150$. This gives $r$ exterior roots represented by the distinct nodes

```math
          z_i=\omega^i\exp(\log X(\omega^{-qi})/r),\qquad 0\le i\lt r.
```

Indeed $z_i^r=X(\omega^{-qi})$ and they belong to different branches. The discrete Fourier coefficients of $L(\omega^{-qi})$ have absolute sum at most $1/150$ by the Taylor series.

Let $B$ be the matrix of coordinatewise multiplication by $(z_i^r)_i$ in the basis obtained by evaluating $1,T,\ldots,T^{r-1}$ at these nodes. The perturbed-grid matrix estimate gives $B=\varphi V^{-1}e^G V$, where $`\|G\|_\infty<1/150`$ and $`\|V\|_\infty\|V^{-1}\|_\infty\le\varphi(1+\Delta)/(1-\Delta)<1.65`$ for $\Delta=e^{1/150}-1$. In Fourier coordinates $G$ is convolution by the sampled logarithm's Fourier coefficients. Column $m$ of $V$ is $\varphi^{m/r} e^{mG/r}e_m$; after removing the diagonal factors the error from the identity has row-sum norm at most $`\sum_{h\ge1}\|G\|^h/h!=\Delta`$. Subtracting the identity before conjugation gives

```math
        \|B^{-2}\|_\infty
        \le\varphi^{-2}\{1+1.65(e^{2/150}-1)\}<1/2 .
```

A signed difference using only the first $r$ sites in each block of $2r$ has a nonzero vector with entries in $`\{0,1,-1\}`$ at the latest differing block. In the evaluation basis the normalized contribution of every earlier block is $B^{-2h}$ times such a vector for some $h\ge1$. Their total maximum norm is strictly less than one by a finite geometric sum. Thus the evaluations cannot all vanish. Irreducibility puts all the nodes among the conjugates of any chosen root, proving dissociation at that root. The mask occupies at least half of every initial prefix, including an incomplete final block. [Perturbed-grid matrix estimate and the consecutive-group test](weighted-subset-packing-on-perturbed-angular-grids-of-growing-size.md#a-dimension-independent-estimate-for-the-matrix)


## At the original prime

Let $P$ be a prime, $x\in\mathbb F_P^\times$, $n=\lceil\log_2 P\rceil$ and $a=\lfloor\log_2 n\rfloor$. Suppose $q+2r<a$ and $f(x)=0$, including when the signed relation is translated by multiplying it by a power of $x$. For a difference $W$ of two binary words of width $j\le a$, the resultant is an integer with

```math
 |\mathop{\rm Res}(f,W)|\le \|f\|_2^{\deg W}\|W\|_2^{\deg f}
                      \le(6a)^{(a-1)/2}\lt P                             \tag{2}
```

when $W\ne0$, by Hadamard's inequality on the Sylvester matrix. Indeed $P>2^{2^a-1}$ and $a\ge67$ here. If $W(x)=0$ the resultant is divisible by $P$ and therefore is zero. By rational irreducibility this is equivalent to $f\mid W$. Conversely $f\mid W$ over $\mathbb Q[T]$ gives integral divisibility by monicity, hence $W(x)=0$. It follows that the **entire equality partition** of the binary words agrees at $x$ and at any complex root of $f$, at every $j\le a$. In particular the half-rate and the position selection apply at $j=a$ for every eligible input with $\mathop{\rm ord}_P(x)\ge n$. The transfer itself requires only the size bound (2). [Original prime-width convention](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For $r=3$, $q=256$, the signed section is irreducible of degree $262$. The following PARI/GP checks also verify the two rational inequalities used for the half-rate.

~~~gp
A=x^2-x-1; B=polrecip(A); r=3; q=256;
f=x^q*subst(A,x,x^r)+subst(B,x,x^r);
if(poldegree(f)!=262 || !polisirreducible(f) || subst(f,x,1)!=-2,error("section"));
if(Mod(f,2)!=Mod((x-1)^q*subst(A,x,x^r),2),error("residual block"));
if(12*(5/8)^64>=1/50,error("Rouche margin"));
if((13/8)*(75/74)>=33/20 || (5/8)^2*(1+33/(20*74))>=1/2,error("matrix margin"));
if(sum(u=1,7,(39/64)^u/(2*u*(2*u-1)))<=347/1000,error("binary margin"));
~~~

## A positive fraction when two has large order modulo the odd part

Continue with the golden $A$ in (1), but now allow arbitrary positive coprime $r,q$ with $q\ge2048r$. Write $q=2^k s$ with $s$ odd and set $`\mathop{\mathrm{ord}}_1(2)=1`$. Fix $0<\delta\le1$. If $`\mathop{\mathrm{ord}}_s(2)\ge\delta s`$, every nontorsion irreducible factor of degree $d$ satisfies

```math
      d\ge \frac{\delta q}{W^K},\qquad
      K=\lceil 1+\log_2(1/\delta)\rceil,\qquad W=4\cdot2^{4K}.          \tag{3}
```

This includes every $q$ whose prime factors lie in a prescribed finite set, with a constant for that set. Indeed for each fixed odd prime $l$, let $`u=\mathop{\mathrm{ord}}_l(2)`$ and $b=v_l(2^u-1)$. Binomial expansion gives $v_l(2^{u l^i}-1)=b+i$, so $`\mathop{\mathrm{ord}}_{l^j}(2)`$ is divisible by $l^{\max(0,j-b)}$. Taking the least common multiple over the fixed primes gives $`\mathop{\mathrm{ord}}_s(2)\gg s`$.

To prove (3), let $\alpha$ be a nontorsion root of the marked factor. The preceding bounds give $h(\alpha)=H/d\le\ln3/(q-2r)$ and $d>12r$: otherwise $q/r-2\le12\ln3(6+120\ln3)<2046$. Modulo two the section is $(T^s-1)^{2^k} A(T^r)$. At an odd residue order $t\mid s$, its multiplicity at a root of exact order $t$ is

```math
              e_t=2^k+2^{v_2(r)}\,\mathbf 1_{t=3}.
```

Indeed $A$ reduces to $X^2+X+1$, and $\gcd(r,t)=1$. Lift a residual root to the root of unity $\zeta$ of the same odd order in the unramified extension of degree $`u_t=\mathop{\mathrm{ord}}_t(2)`$ over $\mathbb Q_2$. Since $\zeta^q=1$, the section has value $`A(\zeta^r)+A^*(\zeta^r)=-2\zeta^r`$. Hensel lifting separates the block reducing to $(T-\bar\zeta)^{e_t}$, whose complementary factor is a unit at $\zeta$. Translation by $\zeta$ makes the block Eisenstein. Consequently the local factor at that residual Frobenius orbit has degree $e_t u_t$, with ramification index $e_t$ and residue degree $u_t$. For clarity, adjoining a root already generates the indicated unramified subfield because the residue of the root generates its residue field. Each of the $u_t$ embeddings over $\mathbb Q_2$ of that unramified field corresponds to one residue root in the same Frobenius orbit, and the lifted block over it is totally ramified. There are $\varphi(t)/u_t$ such orbits at order $t$.

Discard the local factors whose residue roots do not satisfy $T^s=1$, and when $k=0$ also discard those of order three. Their **total degree in the whole section** is at most $2r+2$. The first losses lie in the degree-$`2r`$ polynomial $A(T^r)$ modulo two. At order three the contribution beyond its multiplicity in $A(T^r)$ is only two when $k=0$. The retained local factors therefore account for more than half the degree of the marked factor. For each retained factor $2^k\le e_t\le2^k+1$, including the case $k=0$ after the discard. The order satisfies $u_t\ge\delta t$, since the kernel of $(\mathbb Z/s)^\times\to(\mathbb Z/t)^\times$ has size $\varphi(s)/\varphi(t)\le s/t$. Thus $2^k \delta t\le d$ for every retained order.

If (3) failed, all these orders would have $s/t>W^K$. There are at most $K$ distinct prime divisors of $s$. Indeed the least common multiple of the even totients of its odd prime powers is at most $s/2^{\omega(s)-1}$ when $s>1$, and the case $s=1$ already gives a contradiction. For each retained $t$, some prime $l\mid s$ must satisfy $l^{v_l(s/t)}>W$. Write $b_l$ for the least positive integer for which $l^{b_l}>W$. At least a fraction $1/(2K)$ of the marked local degrees share a choice of $l$. For this choice $Q=q/l^{b_l}$ is divisible by $2^k t$ at every selected factor and $Q<q/W$.

Take $y=\alpha^Q$. With $v(2)=1$ in any of these selected completions, $v(\alpha^t-1)\ge1/e_t$. The inequality $v((1+u)^2-1)\ge\min(2v(u),1+v(u))$ and $2^kt\mid Q$ give $v(y-1)\ge\min(1,2^k/e_t)\ge1/2$. Another $j$ squarings give $v(y^{2^j}-1)\ge j$ for $j\ge1$. The unit $y$ is nontorsion, so $y^{2^j}-1$ has nonzero integral norm. Comparing its finite and archimedean absolute values in $\mathbb Q(\alpha)$ gives

```math
      2^{jd/(2K)}\le |N(y^{2^j}-1)|\le 2^d\exp(2^j d h(y)).
```

With $j=4K$ this forces $h(y)\ge2^{-4K}\ln2$. But $h(y)=Q h(\alpha)<2\ln3/W<2^{-4K}\ln2$, proving (3).

The six-term degree estimate of Dobrowolski gives $M(\alpha)\ge1+0.31d/(6!(q+2r))$, hence a positive binary rate at every width depending only on $\delta$. The same bound applies at the original high-order prime under the prefix condition $q+2r<a$. Choose any irreducible factor vanishing at the input. By the torsion calculation above every cyclotomic root has order at most twelve even when $4\nmid q$, so the high-order mark excludes those factors. For the selected monic factor $G$, $M(G)\le M(f)\le\sqrt6$. At a nonzero difference $V$ of width $j\le a$, the product over the roots of $G$ gives $`|\mathop{\mathrm{Res}}(G,V)|\le a^{\deg G} M(G)^{j-1}<P`$. Thus all word equalities transfer just as in (2). The half-rate proved earlier uses the full irreducibility at dyadic $q$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

For $(r,q)=(2,9)$ the 2-adic factor degrees are $1,6,6$, including the extra multiplicity at order three. For $(r,q)=(5,24)$ they are $4,4,8,18$, including the degree-18 block over the quadratic unramified extension. These can be checked with `vecsort(apply(poldegree,Vec(factorpadic(f,2,8)[,1])))` after forming (1) with the stated exponents.
