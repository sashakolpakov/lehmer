# Retaining powers when sparse tests at many primes all have small gcd

Here is a class of actual signed collisions for which the small-gcd case has a direct positive answer. Let $d=2n$ and take a monic self-reciprocal irreducible polynomial of degree $d$ over $\mathbb F_2$. Lift it to the reciprocal integer polynomial $P$ by keeping the two endpoint coefficients equal to one and choosing $-1$ for every occupied interior coefficient. Use the uniform distribution on these binary irreducibles. Write $D_a$ for the largest number of the first $a$ powers of a root of $P$ with distinct subset sums. The marked polynomial is $P$ itself, since its binary reduction is irreducible.

If instead each occupied coefficient pair is independently given a fair sign, then for every fixed positive $\epsilon$ the probability tends to one that **every width retains at least a fraction $1-\epsilon$**, while all the sparse tests in (1) have small gcd. The probability is over a uniform binary irreducible followed by its signs. The quantitative bound for the discarded fraction is $d^{-1/2+\epsilon}$ with probability tending to one, for every fixed $\epsilon>0$. [Rate from the random signs](the-size-of-the-mahler-measure-of-randomly-signed-reciprocal-irreducibles.md)

For each fixed integer $K\ge2$, a proportion at least $1-(K+1)2^{-K}-o(1)$ of these lifts have **both** of the following properties as $d\to\infty$.

1. At every width $a$, at least $\lceil a/(2K)\rceil$ original positions have distinct subset sums.
2. Simultaneously at every prime $\ell\le\exp((\ln d)^{1/3})$, every nonzero polynomial $S$ over $\mathbb F_\ell$ with at most $d/\ln d$ terms and exponent span at most $d(\ln d)^{1/6}$ satisfies

```math
                    \deg\gcd(\bar P,S)=O(d/\sqrt{\ln d}).            \tag{1}
```

For example $K=8$ gives at least one position in sixteen at all widths on a limiting lower proportion $247/256$ of the class. The probability here is over coefficient masks. Each successful polynomial separately gives admissible original prime inputs, as shown below.

There are also exponentially many such irreducible signed polynomials for which (1) holds and, simultaneously for every $a$,
```math
 a-\left\lfloor\frac{a}{m}\right\rfloor
     \le D_a\le a-\left\lfloor\frac{a}{d+1}\right\rfloor ,
 \qquad m=(1/4-o(1))d.                                              \tag{2}
```
Thus on these inputs the number that must be dropped is of order $a/d$ at large widths, including when the sparse tests may use arbitrary coefficients and repeated factors.

## A direct selection from the end coefficients

If at least two of the first $K$ interior coefficients are occupied, their signs in the specified lift are negative. Put $u=2^{1/(2K)}$. By reciprocity, evaluation from the leading end gives
```math
                  u^{-d}P(u)\le 1-2u^{-K}+u^{-d}<0
```
for large $d$ at fixed $K$. There is a real root $\lambda>u$. Its $`2K`$th power exceeds two, so the largest selected term on the progression $0,2K,4K,\ldots$ dominates the sum of all smaller ones. This proves the first selection bound. Gao's count gives $(1+o(1))2^{n-K}/(2n)$ binary irreducibles per fixed leading pattern, so the proportion with fewer than two occupied coefficients is $(K+1)2^{-K}+o(1)$. [Gao, Theorem 2, bounds (14) and (16)](https://drops.dagstuhl.de/storage/00lipics/lipics-vol225-aofa2022/LIPIcs.AofA.2022.9/LIPIcs.AofA.2022.9.pdf#page=4)

For (2) prescribe ones at the first $s=\lfloor n/2-3\log_2 n\rfloor$ interior positions. This time every occupied coefficient after that prefix may have **either** sign, chosen in reciprocal pairs. Put $m=s-2$ and take the unique $u>1$ satisfying $\sum_{i=1}^m u^{-i}=1$. For large $d$ we have $m\ge2$ and $u\ge(1+\sqrt5)/2>\sqrt2$. Give the first $s$ occupied coefficients negative signs. Then, regardless of all the subsequent coefficients,
```math
 u^{-d}P(u)\le -u^{-s}(u+1)+\sum_{j>s}u^{-j}
             =u^{-s}\bigl((u-1)^{-1}-u-1\bigr)<0 .
```
Keep the first $m-1$ positions out of each $m$. In any comparison of two words on these sites, divide by the power at the largest differing site. In each preceding block of $m$ exponents at least one position is missing. At base $u$, the smaller terms have total absolute value at most
```math
                      \frac{\sum_{i=1}^{m-1}u^{-i}}{1-u^{-m}}=1 .
```
At a real root $\lambda>u$ the total is strictly smaller. This proves the lower bound in (2). In every disjoint interval of $d+1$ sites, a translate of $P$ itself gives a signed collision. A dissociated mask must omit at least one site from each such interval. This proves the upper bound.

## Counting sparse tests including their repeated factors

Start with $n$ independent fair bits for the interior coefficient pairs and the central coefficient. We may fix a prefix of $s$ ones as above or leave it empty. For each remaining bit, an occupied coefficient has a prescribed sign, the same at the reflected site. All probabilities below are uniform over these prescribed signs.

Fix a prime $\ell$ and a monic divisor $g$ of a proposed test polynomial, of degree $r$ and with $g(0)\ne0$. In $A=\mathbb F_\ell[X]/g$, put $Y=X+X^{-1}$. The algebra $A$ is spanned by $1,X$ as a module over $\mathbb F_\ell[Y]$, since $X^2=YX-1$. Hence the minimal polynomial of $Y$ has degree at least $\lceil r/2\rceil$, even when $g$ has repeated factors. After dividing by the unit $X^n$, the free coefficient columns are $1$ and the polynomials $X^j+X^{-j}$ for $1\le j<n-s$. The latter are monic degree-$`j`$ polynomials in $Y$, by the recurrence with initial values $2,Y$. These columns, up to their individual signs, therefore have rank at least $\min(n-s,\lceil r/2\rceil)$. Conditioning on the bits outside an independent set of columns gives
```math
                 \Pr(g\mid\bar P)\le 2^{-\min(n-s,\lceil r/2\rceil)} .
```

Write $T=\lfloor d(\ln d)^{1/6}\rfloor$ and $k=\lfloor d/\ln d\rfloor$. Remove the initial monomial of $S$, which does not affect its gcd with $\bar P$. For each allowed prime there are at most $\sum_{j\le k}\binom{T+1}{j}\ell^j$ such tests. The logarithm of this count is $O(d/(\ln d)^{2/3})$ by the binomial bound. To count monic divisors of any one test, set $b=\lfloor(\ln d)/(2\ln\ell)\rfloor$. There are at most $\sum_{j<b}\ell^j\le\sqrt d$ possible monic irreducibles of positive degree below $b$, each with at most $T+1$ multiplicity choices. The remaining irreducibles have total multiplicity at most $T/b$, giving at most $2^{T/b}$ choices for their subproducts. Thus the logarithm of the divisor count is $O(d/\sqrt{\ln d})$ uniformly over the primes. Taking the union over primes adds at most $(\ln d)^{1/3}$ to this logarithm.

Choose an absolute constant $B$ sufficiently large and put $R=\lceil Bd/\sqrt{\ln d}\rceil$. For large $d$, $R/2<n-s$ in both prefix regimes. The probability that any qualifying test has any divisor of degree at least $R$ in common with $\bar P$ is then $\exp(-\Omega(d/\sqrt{\ln d}))$.

With either choice of prefix, Gao's lower bound (16) gives at least
```math
                 \frac{2^{n-s}}{2n}-(2s+2)\frac{2^{n/2}}{n}
```
irreducible reductions, a fraction at least $1/(3n)$ of the coefficient masks for large $n$. For the empty prefix the same order follows by summing the fixed first-bit counts. Conditioning on irreducibility therefore preserves (1) with probability tending to one. For the long prefix this gives at least $(1-o(1))2^{n-s}/(3n)$ successful signed polynomials for each prespecified reciprocal assignment of the remaining signs.

## Random signs retain a fraction tending to one

Now choose the sign of each occupied interior coefficient independently and fairly, using the same sign at its reflected site. Keep the uniform law on self-reciprocal binary irreducibles. For every fixed $\epsilon>0$, with probability tending to one the same polynomial satisfies (1) and
```math
                      D_a\ge(1-\epsilon)a\quad\text{for every }a\ge1 .
```
This statement has no prescribed coefficient prefix. The probability estimate for (1) is uniform over prespecified signs, so it also holds after randomizing them independently of the support.

To prove the selection, view the random polynomials as functions on the open unit disk. For each fixed prefix length Gao's two bounds show that its absolute coefficient bits become uniform. Their independent random signs therefore give the limiting series $F(z)=1+\sum_{j\ge1}\xi_j z^j$, where the independent $\xi_j$ are zero with probability $1/2$ and take each sign with probability $1/4$. The convergence is in distribution for uniform convergence on compact subsets of the disk: truncating after $k$ terms costs at most $r^{k+1}/(1-r)$ on each radius $r<1$, uniformly in the polynomial and in the limit. The reciprocal dependence in the far coefficients does not change this estimate.

Almost surely the nonconstant part has radius one and its squared coefficients have divergent sum. By the random Taylor series theorem of Nazarov, Nishry and Sodin, its preimages of $-1$ satisfy $\sum_{F(w)=0}(1-|w|)=\infty$ almost surely. For each fixed $B$ the condition that finitely many interior zeros have sum of $-\ln|w|$ exceeding $B$, counted with multiplicity, is open at such functions. To see this, enclose the finitely many zeros in disjoint small disks whose closures omit zero, with nonvanishing boundaries, keeping a strict margin in the sum. Rouché's theorem preserves the zero counts under small changes on these disks. Since $-\ln|w|\ge1-|w|$, the limiting series satisfies this condition with probability one. Hence the probability for the finite polynomials tends to one. The log Mahler measure of a monic unit polynomial equals the full sum of $-\ln|w|$ over its interior zeros. It follows that $\ln M(P)\to\infty$ in probability. The all-width large-measure selection estimate now proves the claim. [Nazarov, Nishry and Sodin, Theorem 1.3](https://arxiv.org/pdf/1301.0529#page=4) · [Uniform selection at large measure](how-many-original-positions-survive-at-large-mahler-measure.md)

The same conclusion about $D_a$ holds with the support chosen **deterministically** under the following condition. Along the sequence of irreducible binary masks, for each fixed $j$ the position of the $`j`$th occupied interior coefficient from the left stays bounded as $d\to\infty$. These bounds may be arbitrarily large functions of $j$. Only the signs are random. Indeed every subsequence has a further subsequence on which each support bit eventually stabilizes. The limiting support is infinite by the hypothesis on the occupied positions. Independent fair signs on that support still meet the two hypotheses of the random Taylor series theorem, even if the support has density zero. The same open-disk argument gives $M(P)\to\infty$ in probability on the further subsequence, proving the assertion along the original sequence. In particular the irreducible reductions modulo two can be prescribed in advance subject to those position bounds.

There is a finite-prefix consequence for numerical tests. Fix any infinite support and put fair signs on it, with constant coefficient one. For each fixed $B>1$ the probability that the first $k$ coefficients admit even one continuation to a unit polynomial of Mahler measure at most $B$ with all coefficients bounded by one in absolute value tends to zero with $k$. Here a continuation may have zeros anywhere beyond the prefix. The continuation events are decreasing in $k$. If they held at every $k$, choose one continuation for each $k$. The resulting polynomials converge locally uniformly to the signed series, while every finite set of its interior zeros has total $-\ln|w|$ at most $\ln B$, by the same persistence-of-zeros argument. The random Taylor series theorem excludes this with probability one.

## A finite example with no four-term detector at three primes

Take $d=60$ and include precisely the negative coefficients at
```math
 1,2,3,4,5,6,7,8,9,12,13,14,15,16,18,20,21,23,25,26,27,28,30
```
and their reflections about $30$, taking the middle term once. The endpoints have coefficient one. At each of $2,3,5$ the polynomial is irreducible, and **every** nonzero polynomial of at most four terms and span at most $120$ has gcd one with it. Nevertheless $D_a\ge a-\lfloor a/9\rfloor$ at every width. For the selection, take $u$ with $\sum_{i=1}^9u^{-i}=1$. The leading terms cancel at $u$, the linear term outweighs the constant, and all other terms are nonpositive. Thus $P$ has a real root larger than $u$.

Here is an exact check in PARI/GP (use a 64 MB stack). On the first 121 sites encode all words with at most two nonzero coefficients by their remainders. Distinct encodings exclude every nonzero relation of weight at most four, since its terms can be split into two groups of at most two. The three numbers of distinct encodings are 7382, 29283 and 116645.

```gp
verify() = {
  my(d=60, occ=[1,2,3,4,5,6,7,8,9,12,13,14,15,16,18,20,21,23,25,26,27,28,30]);
  my(f=x^d+1-sum(i=1,#occ,x^occ[i]+if(2*occ[i]==d,0,x^(d-occ[i]))));
  foreach([2,3,5],p,
    my(fm=f*Mod(1,p), width=121);
    if(!polisirreducible(fm),error("reducible"));
    my(v=vector(width,i,liftpol(Mod(x*Mod(1,p),fm)^(i-1))),synd=List());
    listput(synd,0);
    for(i=1,width,for(a=1,p-1,
      listput(synd,subst(lift(a*v[i]),x,p));
      for(j=1,i-1,for(b=1,p-1,
        listput(synd,subst(lift(a*v[i]+b*v[j]),x,p))
      ))
    ));
    if(#Set(Vec(synd))!=#synd,error("sparse return at prime ",p));
    print(p," ",#synd)
  )
};
verify();
```

## Original prime inputs and scope

Fix one of the successful $P$ and its nontorsion root $\lambda$. Completely split primes have positive density. In a dyadic interval $[Z,2Z]$ a reducing root with multiplicative order below $\lceil\log_2 p\rceil$ forces $p$ to divide $N(\lambda^j-1)$ for some $j=O(\ln Z)$. For fixed $P$ the sum of the logarithms of these nonzero absolute norms is $O_P((\ln Z)^2)$, so only $O_P(\ln Z)$ primes are lost. At every remaining sufficiently large split prime the prescribed width $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ exceeds $d$. A signed word of width $a$ with nonzero native value has absolute norm at most $a^d M(P)^a<p$, so every signed equality on the original positions transfers in both directions. [Transfer of the labeled sums](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md)

The deterministic selection uses a real conjugate. The random-sign selection uses the total contribution of the interior roots. Both apply outside the range of sparse gcd certificates in (1). A bound uniform over the exceptional coefficient masks and signs remains open.
