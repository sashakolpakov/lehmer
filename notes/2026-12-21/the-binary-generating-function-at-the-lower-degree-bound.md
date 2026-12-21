# The binary generating function at the lower degree bound

## A finite correction at every fixed fraction of the width

Consider any sequence of strict degree records as in [the finite determinant calculation](linear-binary-averages-at-a-degree-record.md#a-finite-width-at-which-the-degree-term-survives). Assume they approach the lower bound there,

~~~math
   H=\ln M(P),\quad d=\deg P\longrightarrow\infty,\qquad
   H\left(\frac{\ln d}{\ln\ln d}\right)^3\longrightarrow 9/4 .
~~~

The existence of such a sequence is unknown. Fix any real $A>0$ and use

~~~math
       X=d\ln d,\qquad n=\lceil AX/H\rceil,\qquad
       \sigma=H+\frac X{2n}.
~~~

Let $x$ be a root of $P$, or a reduction at any $n$-bit prime with a root of $P$. Write $Y(w)$ for the number of ordinary binary sums of $1,x,\ldots,x^{w-1}$. Use the [same lattice cost](the-lattice-cost-of-a-binary-subset-sum-average.md#a-two-sided-variational-estimate) $C_v(I)$ on sets of sites. At the algebraic root use the kernel of exact evaluation. We prove for every fixed $a>0$, at $w=\lceil an\rceil$,

~~~math
 \begin{aligned}
  \ln Y(w)&=wH+X/2+o(X),

  \\ \boxed{\displaystyle
  C_t([0,w))=\min\{wt,wH+X/2\}+o(X)}
                 &\qquad (0\le t\le\sqrt H).
 \end{aligned}                                                       \tag{1}
~~~

The error is uniform in $t$. In fact at $v=\sqrt H$ there is a uniform estimate for **all** $J\subseteq[0,w)$,

~~~math
         C_v(J)\ge |J|\left(H+\frac X{2w}\right)-o(X).              \tag{2}
~~~

Any mask containing an interval of length at least $\delta n$ for a fixed $\delta>0$ has the stronger lower bound $H|J|+X/2-o(X)$. All intervals of positions use integer sites. Floors or ceilings at fixed endpoints have no effect on the conclusions.

Here is the generating function consequence. Draw $q$ independent uniform binary masks on the first $n$ sites. For $0\le k\le n$ let $N_k$ count vectors in $`\{-1,0,1\}^n`$ with $k$ nonzero coordinates giving the zero sum on **every** mask. Suppose $q\sigma\to c$ with $0<c<\infty$. Equivalently $q\ln Y(n)/n\to c$. For every fixed $z>0$,

~~~math
 \boxed{\displaystyle
       \lim\frac1n\ln\mathbb E\sum_{k=0}^n z^k N_k
                        =\max\{0,\ln(1+2z)-c\}.}                     \tag{3}
~~~

At the same time with probability tending to one the largest fiber on binary inputs has log size $n(\ln2-c)_++o(n)$. The log support and every Rényi entropy of nonnegative order of the vector of readings of a uniform binary input are $n\min(c,\ln2)+o(n)$ for such masks. In particular the transition uses $qH(1+1/(2A))$ to leading order. The extra term persists for **every fixed** $A$, even where $nH$ is smaller than $X/2$.

## Near equality in the angular estimate

Use the notation and [equations (5)–(9)](linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) of the record calculation. We can start that calculation at $N=\lceil 8X/H\rceil$, since all fixed multiples of our width are comparable with $N$. Thus $H_{\lfloor X\rfloor}\ge H/2$, every power preserves degree, and at each shift count $m\asymp n$,

~~~math
                2E_P(m)=X+o(X).
~~~

Here and below fixed constants may depend on the width ratios. In the circle energy $\mathcal E$ write $\nu$ for the optimizing density of $P$ at $m$ and $\nu_r$ for the optimizer of $P_r$ at $\lfloor N/r\rfloor-d$ for the primes in that proof. Put $L=\ln(1/H)$, and use the same weights $l,b_r$ at parameter zero. We claim

~~~math
          \mathcal E\left(\nu+\sum_r (b_r/l)\nu_r\right)=o(X).        \tag{4}
~~~

Indeed the energy before dividing by $l^2$, divided by $d$, is bounded above by

~~~math
       (X/d+o(\ln d)) S-2l\sum_r b_r\ln r
                                   +2(1+o(1))H WU .
~~~

This is exactly the expansion leading to (9) there. Using $m$ at the distinguished polynomial changes none of the bounds, since $m\asymp N$, $2E_P(m)=X+o(X)$ and its potential error is $o(H)$. The [weight calculation at equality](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights) gives

~~~math
 \begin{aligned}
     D_*&=\frac{H^{-1/3}L}{3(2/3)^{2/3}}=(1+o(1))\ln d,
     \\ 2l\sum_r b_r\ln r-2H WU&=D_* S+o(H^{1/3}L),
     \\ S&\asymp l^2\asymp H^{2/3},\qquad
     W=O(1),\quad U=O(H^{-2/3} L).
 \end{aligned}
~~~

The error is $o(l^2\ln d)$ and energy is nonnegative, proving (4).

## Other factors cannot cancel this contribution

Let $Q$ be any monic integral unit polynomial of degree $O(d)$ and log measure $O(H)$ with $E_Q(m)=O(X)$. With $\mu_Q$ the sum of the folded root measures, we have

~~~math
                      \mathcal B(\nu,\mu_Q)\ge-o(X).                 \tag{5}
~~~

For $Q=1$ the claim is immediate. Otherwise use its optimizer $\nu_Q$ at $m$, whose energy is $O(X)$. Cauchy–Schwarz in (4) gives

~~~math
      \mathcal B(\nu,\nu_Q)
          =-\sum_r (b_r/l)\mathcal B(\nu_r,\nu_Q)+o(X).
~~~

If $P_r$ divides $Q$, then $rH\le\ln M(Q)$, so only bounded primes occur. Each contributes $O(X)b_r/l=o(X)$ since $b_r=O(H^{2/3})$. For every other prime the two potential comparisons and the nonzero integral resultant give

~~~math
                   \mathcal B(\nu_r,\nu_Q)\le O(d(r+1)H).
~~~

In fact the potential errors are $o(rH)$ and $O(X/m)=O(H)$ respectively. The weighted sum of these upper bounds is $O(dH(U+W)/l)=O(dL)=o(X)$. Finally $`V*\mu_Q\ge V*\nu_Q-O(H)`$ for the logarithmic kernel $V$, and $\nu$ has mass $d$. This proves (5).

Suppose $G$ is a monic integral multiple of $P$ with unit constant term and

~~~math
             \deg G=o(X),\qquad \ln M(G)=O(H),\qquad
             E_G(m)=O(X),\qquad m\asymp n .
~~~

Write $G=P Q D$ with $D$ cyclotomic, including all multiplicities, and $Q$ containing the remaining nontorsion factors. The bound $H_{\lfloor X\rfloor}\ge H/2$ gives only a bounded number of factors in $Q$ counting multiplicities. Each has degree $b=O(d)$. Indeed apply the [fourth root bound (2) for a multiple](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) to $G$ to get

~~~math
       b^{3/4}m^{1/4}\ln^{3/4}(m/b)\ll X,\qquad
       b\ll XH^{1/3}/\ln(1/H)=O(d).
~~~

Here $b\le X$ and $m\asymp X/H$. Each irreducible factor has excess $O(X)$ at $m$ by Hadamard and integrality of its discriminant. The [signed sum estimate following (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives $E_Q(m)=O(X)$ by addition, and $E_D(m)=O(X)$ by subtraction from $G$. Subadditivity gives $E_D(N)=O(X)$ as well.

Now use (5) for $Q$ and the [cyclotomic pairing estimate in the proof of (10)](linear-binary-averages-at-a-degree-record.md#removing-the-cyclotomic-part-at-the-required-scale) for $D$. We get $\mathcal B(\nu,\mu_Q+\mu_D)\ge-o(X)$. In the variational formula for $G$ at $m$ test with $\nu+\deg(QD)$, adding a constant density. This has the right mass and cap and constants pair to zero. The error $\deg G/2$ is $o(X)$, giving

~~~math
                     E_G(m)\ge E_P(m)-o(X)=X/2-o(X).                 \tag{6}
~~~

The lower bound applies even when $mH$ is a small fixed fraction of $X$. At these shorter widths the extra measure of a nontorsion factor by itself would not exclude cancellation.

## Paying the same excess on short intervals

Write $C_v(w)=C_v([0,w))$, $v=\sqrt H$. We first prove

~~~math
                        C_v(w)=wH+X/2+o(X).                          \tag{7}
~~~

We detail the changes to [the consecutive-width argument](linear-binary-averages-at-a-degree-record.md#a-common-cost-for-intervals-and-larger-masks). All the lattice calculations through $w$ agree at the prime and the unit. Indeed the shifts of $P$ at width $4w$ give a trial of cost $O_a(X)=o(\ln p)$ at $v$. Every minimizing row from a subset of $[0,w)$ and its translates by $0,\ldots,d-1$ belong to the largest-rank minimizer at $4w$ by nesting. If nonzero modulo $P$, these translates span the degree-$`d`$ remainder space. Adding the lattice of fitting shifts of $P$ to the minimizer would give full rank with log determinant $O_a(X)$ in the prime kernel of determinant $p$, impossible. The same argument applies below $v$. The binary partitions also agree since $w^d e^{wH}<p$.

A trial with the fitting shifts gives $C_v(w)\le (w-d)H+dv+E_P(w-d)=wH+X/2+o(X)$. For any site set, appending a new site at either extreme increases the cost by at least $H$. Indeed an inactive coordinate costs $v$, and an active coordinate gives an orthogonal quotient of length at least $e^H$ by the extreme-coefficient argument in the linked proof.

At widths in $[w/2,w]$ the codimensions of greatest-rank minimizers are $O_a(X/v)=o(w)$. They are nonincreasing by nesting the two translates, so some consecutive pair $j,j+1$ has the same codimension $k$. At $j$ the minimizing lattice consists of the fitting multiples of a primitive $G$ of degree $k$, divisible by $P$ and with nonzero ends. Put $m=j-k\asymp n$. Its shift volume has log at most $C_v(j)=O_a(X)$, so $\ln M(G)=O_a(H)$ by Jensen and $G$ is monic up to sign with unit constant term. Also $k=o(X)$ by the disjoint block bound

~~~math
                (k/2)\ln\lfloor j/k\rfloor\le\ln T_G(m).
~~~

Hence (6) gives $C_v(j)=kv+m\ln M(G)+E_G(m)\ge jH+X/2-o(X)$. Append sites to obtain (7). Starting with any interval of length $\lceil\delta n\rceil$ and adding sites at the extremes gives the corresponding bound for a mask containing this interval.

The [last step of the record calculation](linear-binary-averages-at-a-degree-record.md#returning-to-the-two-finite-counts) now gives the first line of (1). Indeed the scalar estimate with auxiliary integer $\lfloor1/H\rfloor$ bounds the negative log of the peak below by $(1-o(1))C_v(w)$, while the projected cube gives $\ln Y(w)\le \ln T_P(w-d)+O(d\ln(2w/d))=wH+X/2+o(X)$. The same estimates hold at the algebraic root by the torsion-free version of the scalar estimate.

## Transferring the correction to arbitrary sets

Put $a_i=C_v(i)-C_v(i-1)-H$ for $1\le i\le w$. These numbers are nonnegative. Choose a fixed $0<\epsilon<1/3$ and put $u=\lfloor\epsilon w\rfloor$. Equation (7) gives

~~~math
                      \sum_{i=1}^u a_i=X/2+o(X).
~~~

Start at any $r$ between $0$ and $w-u$, visit the next $u$ positions beginning with $r$ in increasing order, and complete the ordering by appending one site at a time at either extreme of the visited interval. In the ordering restricted to $J$, each increment of cost is at least the increment for the full ordering by [submodularity](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting). Translation preserves costs. Hence

~~~math
          C_v(J)-H|J|\ge \sum_{i=1}^u a_i{\bf1}_J(r+i-1).
~~~

For fixed $i$ at most $u-1$ elements of $J$ are missed as $r$ varies. Averaging gives a lower bound $(|J|-u+1)_+(X/2+o(X))/(w-u+1)$. Let $\epsilon$ decrease after taking the large degree limit. This proves (2) uniformly in $J$.

Finally choose a minimizing lattice at $0<t\le v$ on the full interval, and let $J$ be its active coordinates and $k$ its codimension on $J$. We have $\ln\det M\le C_v(w)=O_a(X)$. The [active coordinate estimate (2)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) gives

~~~math
             k\ln(1/(1-e^{-2t}))\le 2\ln\det M,
~~~

so $kv=o(X)$. Testing the same lattice at $v$ on $J$ gives

~~~math
 \begin{aligned}
    C_t(w)&\ge (w-|J|)t+C_v(J)-kv
           \\ &\ge(w-|J|)t+|J|\left(H+\frac X{2w}\right)-o(X).
 \end{aligned}
~~~

The minimum over $|J|$ is at an endpoint. The upper bounds follow by testing zero and using (7). At $t=0$ the cost is zero. This proves (1).

## The series and its individual coefficients

Apply [the arbitrary-list formulas (1) and (5)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-generating-function-of-simultaneous-returns) with $q$ rows. The log mean in (3) is

~~~math
                 n\ln(1+2z)-q C_{\ln(1+2z)/q}(n)+o(n).
~~~

Here $q\asymp1/H$ and the threshold is $O_z(H)$, so (1) gives (3). The same substitution with $\ln 2$ gives the claims about binary fibers and entropy.

Write $J(u)=-u\ln u-(1-u)\ln(1-u)+u\ln 2$ with the continuous endpoint conventions. For every sequence of integers $k$ with $k/n\to u\in(0,1]$ we have

~~~math
 \begin{aligned}
 J(u)-c
     &\le \liminf \frac{\ln\mathbb E N_k}n
      \le \limsup \frac{\ln\mathbb E N_k}n
     \\ &\le
     \begin{cases}
      u\ln(2/(e^c-1)),& u<1-e^{-c},
      \\ J(u)-c,&u\ge 1-e^{-c}.
     \end{cases}
 \end{aligned}                                                       \tag{8}
~~~

For the upper bound use the positive series at $z=(e^c-1)/2$ in the first range, and $z=u/(2(1-u))$ in the second, with a subsequent limit $z\to\infty$ at one. For the lower bound fix **any** support of size $k$. Give its signs independent fair values. After one uniform mask each digit has the law of the difference of two independent fair bits. The probability of zero, averaged over the signs, is thus at least $1/Y(n)$ by Cauchy–Schwarz. Average the $`q`$th power of the conditional one-mask success probability over the signs. Jensen bounds the result below by $Y(n)^{-q}$. This gives $\mathbb E N_k\ge\binom nk2^k Y(n)^{-q}$, proving (8).

Consequently above the corner and at the corner the series determines the rate of **one specified coefficient**. Below the corner, applying the same lower bound on a prefix of length $\lfloor rn\rfloor$ with $u<r\le1$ improves the lower bound to

~~~math
          \sup_{u\le r\le1}\{rJ(u/r)-c(rA+1/2)/(A+1/2)\}
~~~

by (1) and continuity. This still allows a gap. Taking the generating function alone does not justify equality throughout that range.

For $q\sigma\to c>\ln3$, choose $z>1$ with $\ln(1+2z)<c$. Equation (3) and Markov give exponentially small probability of a surviving nonzero difference of weight at least $\delta n$ for any fixed $\delta>0$. Removing the support of a largest survivor therefore gives injectivity on the remaining positions after $o(n)$ deletions in probability, since disjoint survivors add. The number of masks used still diverges as $H\to0$. These results constrain a sequence approaching the lower degree bound without proving uniform exponential growth.

## Dropping the degree record hypothesis

All the conclusions here extend to **every** sequence of nontorsion algebraic units with $H(\ln d/\ln\ln d)^3\to9/4$. We give the changes to the proof, including the treatment of powers that lose degree.

There are at most $\log_2 d$ primes $r$ with $\deg P_r<d$. For each such prime there are distinct conjugates whose quotient has order $r$. Raising them to a product of other primes preserves this property. Thus if we multiply the exponents successively by the exceptional primes, each step lowers the current degree by an integer factor at least two. This proves the claim.

Omit those primes from the proof of (4) and from the lower bound (9) in the record calculation. This changes none of their leading terms. Indeed there are $O(\ln d)=O(H^{-1/3}L)$ omitted primes, each with $b_r=O(H^{2/3})$, so the lost weight is $o(1)$ and the lost sum of squares is $o(H^{2/3})$. The loss in the weighted prime sum is $o(H^{-2/3}L)$ and that in the weighted log prime sum is $o(L)$. At retained primes the interleaving, determinant and resultant inequalities are unchanged. The lower degree bound for all units still gives $H_{\lfloor X\rfloor}\ge H/2$ eventually. For the [cyclotomic pairing estimate](linear-binary-averages-at-a-degree-record.md#removing-the-cyclotomic-part-at-the-required-scale) use primes in $[H^{-1/2},2H^{-1/2}]$ and again discard degree drops. Their number before removal is $\gg H^{-1/2}/L$, so the remaining count tends to infinity. The comparison of widths there uses only $\ln q=O(L)$ and the error requires $qH=o(1)$, both valid. No other step needs the record property.
