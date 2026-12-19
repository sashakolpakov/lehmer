# Adding several phases at a single return

A large subset of the common returns gives an alphabet that can be read without any collisions at **every** list of sufficiently separated positions. The same alphabet works when each input can shift independently within its slot, and the sum recovers these shifts too. This permits direct sums with size $p^{1-o(1)}$ at the original prime.

We also get a set $Z$ of size $p^{1/3+o(1)}$ with a sharp distinction between two types of scalars. Among $p^{1/3+o(1)}$ different scalars given by short signed polynomials, exactly $p^{1/6+o(1)}$ have a small sum with $Z$. At all others the two copies of $Z$ add directly. The distinction can be tested by replacing $x$ by $x^{-1}$.

## Independent positions in the prime

Use the [irreducible selection](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime) assuming failure of uniform growth. Thus $p$ has bit length $n=2^j$ and $x$ is a minimizing multiplier of order at least $n$. Put

~~~math
 B=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},\qquad
 S=\ln|B|,\quad Q=2S-\ln|B+x^n\cdot B|,\quad \rho=S/n,
 \qquad P_0=\ln p .
~~~

Dots denote scalar multiplication. Write

~~~math
 \begin{gathered}
 m=\left\lfloor \frac{nQ}{2(S-Q)}\right\rfloor,\quad
 h=\lfloor m/\ln m\rfloor,\quad G=m+h,\quad
 N=\left\lfloor\frac{P_0-3S}{\rho}\right\rfloor,
 \\ c_t=x^t+x^{-t},\qquad D=\bigcap_{s=0}^n x^s\cdot(B-B).
 \end{gathered}
~~~

Here $m\to\infty$, $m=o(n)$ and $N/n\to\infty$.

**Theorem 1.** At every minimizing pair on the selected sequence, there is a set $F\subset D$ containing zero, with

~~~math
     \ln|F|=(1+o(1))Q/2,\qquad F+x\cdot F\subset D,\qquad
                          |F+x\cdot F|=|F|^2 .                       \tag{1}
~~~

In fact $F$ can be taken inside the set $E$ in the [two-mask construction (4)](simultaneous-returns-at-the-irreducible-selection.md#an-exact-size-comparison-with-the-largest-overlap), preserving its independent translated copies on disjoint binary masks at every start.

Take **any** list of integer starts $m\le b_1<\cdots<b_k$ with $b_{i+1}-b_i\ge G$. In slot $i$ either do nothing, or choose a nonzero $f_i\in F$ and an integer $0\le r_i\le h$. Sum over used slots.

* If all used positions satisfy $b_i+r_i\le N$, the value $\sum_i x^{b_i+r_i} f_i$ determines all choices, including which slots were used.
* If all used positions satisfy $2(b_i+r_i)+1\le N$, the same holds for $\sum_i c_{b_i+r_i} f_i$. Two independent copies of this latter sum, one multiplied by $x$, are also recovered from their total.

In particular, using $b_i=iG$ through the respective limits and allowing room for the full shift in the last slot, the first construction and the doubled second construction each give at least $p^{1-o(1)}$ distinct outputs. This size follows because each slot has $1+(h+1)(|F|-1)$ choices, $m\rho\sim Q/2$ and $N\rho\sim P_0$.

## A transition for sums with dilates

For $m\le T\le (N-1)/2$ put

~~~math
             Z_T=\sum_{1\le i\le \lfloor T/G\rfloor} c_{iG}\cdot F .
~~~

The empty sum is $`\{0\}`$. Uniformly in the indicated range,

~~~math
            \ln|Z_T|=\lfloor T/G\rfloor\ln|F|
                                  =(T/N)P_0+o(P_0).
~~~

**Theorem 2.** For all nonnegative integers $s$ with $2(T+s)\le N$,

~~~math
 \boxed{\displaystyle
       \ln |Z_T+c_s\cdot Z_T|
               =\frac{T+\min(s,T)}N P_0+o(P_0).}                      \tag{2}
~~~

For the same $s$, take any integral Laurent polynomial $f$ supported on $[-s,s]$ with coefficients of magnitude at most $n^4$. Put $\lambda=f(x)$. Then

~~~math
 \boxed{\begin{aligned}
   f(x)=f(x^{-1})&\ \Longrightarrow
       \ \ln|Z_T+\lambda\cdot Z_T|\le ((T+s)/N)P_0+o(P_0),
   \\ f(x)\ne f(x^{-1})&\ \Longrightarrow
                   \ |Z_T+\lambda\cdot Z_T|=|Z_T|^2 .
 \end{aligned}}                                                       \tag{3}
~~~

For $T=\lfloor\gamma N\rfloor$, $s=\lfloor\sigma N\rfloor$ with fixed $0<\sigma<\gamma$ and $\gamma+\sigma\le 1/2$, the set of all these scalars has size $p^{2\sigma+o(1)}$. Exactly $p^{\sigma+o(1)}$ belong to the first case. In particular every other scalar gives directness. The same set $Z_T$ works throughout the stated range of $s$. The exponents in the introduction use $\gamma=1/3$ and $\sigma=1/6$.

## Lifting and reflecting

Write $O=\mathbb Z[\alpha]$, where $\alpha$ is the selected unit lifting $x$, and $d=\deg\alpha$, $H=\ln M(\alpha)$. From the selection,

~~~math
      S=nH+Q+o(Q),\qquad d=o(Q),\qquad d\ln n=o(S),
      \qquad Q=o(S),\qquad H\sim\rho\to0,\qquad mH\sim Q/2.           \tag{4}
~~~

We have $N\le n^2$ eventually since $\rho\gg(\ln j/j)^3$. Any equality modulo $p$ of the Laurent expressions used below with difference supported on an interval of exponent span at most $N+2n$ and with coefficient one-norm at most $n^{20}$ lifts to equality at $\alpha$. Indeed clear a common Laurent monomial. A nonzero difference at $\alpha$ would have absolute norm with log at most

~~~math
       (N+2n)H+20d\ln n\le P_0-S+o(S)\lt P_0 .
~~~

The converse holds by reduction. In particular one can lift all the representations in $D$ consistently. We use the same letters for lifted sets when working in $O$. Let $A$ be multiplication by $\alpha$ and let $\tau$ be the field involution sending $\alpha$ to $\alpha^{-1}$. The [construction by reflection](simultaneous-returns-at-the-irreducible-selection.md#taking-half-the-logarithmic-size-by-reflection) gives

~~~math
       E\subset D,\quad \ln |E|\sim Q/2,\quad E+x\cdot E\subset D,\quad
       Rv=v\quad(v\in E),\qquad Rv=\alpha^{2n-1}\tau(v).
~~~

Here $RA=A^{-1}R$, $RD=D$, and every element of $D$ has a signed representation on $[0,n)$ as well as on each of the $n$ later windows. In particular a relation between two strings in Theorem 1 lifts. In the first case its exponents fit in $[0,N+n]$, and in the second in $[-N/2,N/2+n+1]$. The input contains at most $O(N)$ terms and the signed words have length $n$.

The following simple observation will also be useful on other subspaces. On any rational linear space $V$ satisfying $Rv=\pm A^a v$ for fixed sign and integer $a$, addition of $V$ and $A^t V$ is direct for every $t\ne0$. Apply $R$ to a zero sum, cancel the common signed power and use $\alpha^t\ne\alpha^{-t}$.

## A bound independent of the number of earlier terms

Set $g=m$. Define $\mathcal L$ to consist of all finite sums

~~~math
                      \sum_{i\ge0} A^{-i} z_i
~~~

in which $z_i$ is a sum of signed elements of $D$ and the total number of these elements for $jg\le i<(j+1)g$ is at most $100$ for each $j\ge0$. We allow zeros. There is no upper bound on the number of occupied intervals. Define

~~~math
 \begin{aligned}
    Y&=\{v\in D-D: A^g v\in\mathcal L\},
    \\ Y'&=\{v\in D-A^r D\text{ for some }0\le r\le h:
                                               A^g v\in\mathcal L\}.
 \end{aligned}
~~~

We will need three bounds. Write $`V_+=\{v:Rv=v\}`$.

~~~math
 \boxed{\begin{aligned}
      \ln |Y'|&\le Q/2+o(Q),
      \\ \ln |Y'\cap V|&\le Q/4+o(Q)
               &&\text{if }Rv=\pm A^a v\text{ on }V,
      \\ \ln |Y\cap V_+|&=o(Q).
 \end{aligned}}                                                       \tag{5}
~~~

In the second line $V$ and $a$ may vary. The last line uses representations in both time directions. A separate estimate charging the number of summands in the entire string would introduce a loss that need not be negligible here.

### Covariances of two windows

Use the power basis of $O$ and the [Lewis norms (6)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) with covariance $B_w$, so that the squared norm is $`v^* B_w^{-1}v`$. All matrices here are real and $`*`$ means transpose. For a positive definite matrix $C$ put

~~~math
       \lambda(C)=\tfrac12\ln\det C,\qquad
       \|v\|_C^2=v^*C^{-1}v,\qquad C[s]=A^s C(A^s)^*.
~~~

The identity and $A$ contract from $B_w$ to $B_{w+1}$. Equivalently $B_{w+1}$ dominates both $B_w$ and $B_w[1]$ in positive semidefinite order. Every covariance family used below retains these two dominations. They are preserved by fixed shifts, positive sums and addition of inverses followed by inversion.

We recall the [rank and Gaussian argument (10)–(11)](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks). For any such family $C_w$, starting width $w_0$ and fixed $K$, one has

~~~math
      \ln\#\{v\in O:\|v\|_{C_{w_0}}\le K\sqrt d\}
                    \le \lambda(C_{w_0+d})_++O_K(d).                  \tag{6}
~~~

Indeed maximize minus log covolume over all sublattices of $O$ at each width, breaking ties by largest rank. Orthogonal quotients of the maximizer by primitive sublattices have covolume at most one, whereas nonzero sublattices of the projected lattice at the next width have covolume strictly greater than one. The two contractions thus carry the maximizer into the next, by projecting its image as in the cited proof. A nonzero maximizer reaches full rank within $d$ steps because the span cannot be a proper nonzero rational invariant space for $A$ by irreducibility. Its objective never decreases, and at full rank the optimizer is $O$. This gives the positive part in (6). Apply the [lattice Gaussian bound at threshold zero](guessing-the-block-readings-from-their-total.md#a-gaussian-bound-controlled-by-a-single-threshold) and remove the weights on the indicated ball for the $O_K(d)$ error.

For a nonempty finite list $J$ of starts define

~~~math
         C_w(J)=\left(\sum_{s\in J} B_w[s]^{-1}\right)^{-1},
            \qquad C_w=C_w(\{0,n\}).
~~~

For $w=n+d$ or $n+d+1$ and any list of bounded size and span $k\le n$,

~~~math
                         \lambda(C_w(J))=S-kH+o(Q).                   \tag{7}
~~~

For the upper bound at these widths or any $w\in[n,2n+2d]$, the two extremes alone give $\lambda(C_w(J))\le \lambda(B_w)-kH$. This is [the exterior power estimate (2)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#upper-bound-from-the-two-extreme-blocks). Use $\lambda(B_w)=wH+Q+o(Q)$ by the [width comparison (5)](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#volumes-at-both-widths). For the lower bound, at width $n$ the ball of radius $\sqrt{|J|d}$ contains all common signed readings, of log count $(S-kH)_++o(Q)$ by the [law for common sums (1)](reducing-the-common-signed-sums-at-the-size-of-the-excess.md#the-law). Now (6) gives the assertion at $n+d$ since $S-kH\ge Q+o(Q)$. The next width follows by contraction. Repeated starts are harmless for bounded lists.

In the next calculations fix either $w=n+d$ or $w=n+d+1$. Write $C=C_w$. Put

~~~math
 C^- = C_w(\{0,n-g\}),\qquad C^+ = C_w(\{g,n\}),\qquad
 L^\pm = C^\pm+C+C[\pm g].
~~~

Then

~~~math
       \lambda(C)=Q+o(Q),\qquad
       \lambda(L^\pm)=Q+gH+o(Q).                                      \tag{8}
~~~

Indeed adding either $C$ or $C[\pm g]$ to $C^\pm$ increases $\lambda$ by $o(Q)$. Use

~~~math
        \lambda(M+J)-\lambda(M)
              =\lambda(J)-\lambda((M^{-1}+J^{-1})^{-1}).
~~~

The lists for each such inverse sum have span $n$, so (7) applies. The increases bound the joint increase since $\lambda(M+J)-\lambda(M)$ decreases in $M$ for $J\ge0$, by the determinant formula with $I+J^{1/2}M^{-1}J^{1/2}$.

Also $`\lambda(C_w(\{h,n\})+C)=Q+o(Q)`$ by (7), $hH=o(Q)$ and the same identity. The covariance $`C_w(\{h,n\})`$ accommodates all the differences $D-A^rD$ in $Y'$ at width $n$ with radius $O(\sqrt d)$, by membership at both starts.

### A determinant ratio for all earlier intervals

For either sign and integer $k\ge0$ define

~~~math
       L_k^\pm=\sum_{j=0}^k 2^j L^\pm[\pm jg],\qquad
                             M_k^\pm=L_k^\pm[\pm g].
~~~

These formulas define families at every width by using the corresponding $B_w$ in all expressions. At $w=n$, membership $A^g v\in\mathcal L$ using intervals through $k$ gives $`\|v\|_{M_k^-}\ll\sqrt d`$. Indeed if $i=jg+b$ with $0\le b<g$, then $A^{-b}D$ has signed representations at $0,n-g$, so the sum of those at most $100$ inputs has $L^-$ norm $O(\sqrt d)$. The squared norm for a sum of covariances is the minimum of the sum of the squared norms over corresponding decompositions, by least squares. Thus the squared cost is at most $O(d)\sum_{j\ge0}2^{-j}$. If $Rv=v$, reflecting the same representation also gives $`\|v\|_{M_k^+}\ll\sqrt d`$, using $A^b D$ at $g,n$. These bounds continue to hold at width $n+1$ both for $v$ and $Av$ by contraction.

For the determinant calculation return to $w=n+d$ or $n+d+1$. For any positive covariance $L$ put $J_k=\sum_{j=0}^k 2^j L[\pm jg]$, $M_k=J_k[\pm g]$. We claim

~~~math
      \lambda(M_k+L)-\lambda(M_k)\ge gH-\tfrac d2\ln2 .              \tag{9}
~~~

Indeed $J_{k+1}=L+2M_k$ and $\lambda(M_k)=\lambda(J_k)$ by unimodularity. The differences

~~~math
       \lambda(J_{k+1})-\lambda(J_k)
          =\tfrac d2\ln2+\lambda(M_k+L/2)-\lambda(M_k)
~~~

are nonincreasing, as $M_k$ increases. Their limit is at least $gH$. To check this, $J_k$ dominates each of $L$ and $L[\pm kg]$, hence also their average. The latter has $\lambda$ at least $\lambda(L)+kgH-(d/2)\ln2$ by taking the product of the largest singular values of $L^{-1/2} A^{\pm kg} L^{1/2}$ corresponding to the expanding eigenvalues and using exterior powers. Thus every difference is at least $gH$, proving (9).

Apply (9) to $L=L^\pm$. We may replace $L$ inside the left side by $C$ at cost $o(Q)$, uniformly in $k$. Indeed $C+C[\pm g]\le L$, and

~~~math
       \lambda(C+C[\pm g])\ge\lambda(C)+gH
~~~

by the same exterior power bound. By (8) the change to $C+C[\pm g]$ costs $o(Q)$ before adding $M_k$ and hence at most that much afterwards. Removing $C[\pm g]$ then costs at most $(d/2)\ln2$ since $M_k$ dominates it. We obtain

~~~math
 \lambda(C^{-1}+(M_k^\pm)^{-1})-\lambda(C^{-1})
       =\lambda(M_k^\pm+C)-\lambda(M_k^\pm)\ge gH-o(Q).                \tag{10}
~~~

For $Y'$ replace the base covariance $C$ by $`C+C_w(\{h,n\})`$. The left difference only increases and the base log determinant increases by $o(Q)$. Thus (6) applied with the two norms added in squares gives the first line of (5). At starting width $n+1$ both $Y'$ and $AY'$ have the corresponding bounds, so their sum has log size at most $Q-gH+o(Q)$. This proves the second line by taking $Y'\cap V$ in both copies and using directness. In these applications with a fixed $k$ we first restrict to the inputs using intervals through $k$. The bounds are uniform in $k$ and these sets increase to the desired ones.

### Keeping both directions

To add the gains from both signs in (10) consider the loss of additivity

~~~math
  \lambda(I+J)+\lambda(I+K)-\lambda(I+J+K)
~~~

for positive semidefinite $J,K$. It increases in either input by the decreasing-increment property. Normalize the base inverse covariance to the identity by congruence with $C^{1/2}$. The two extra terms in (10) are dominated by $`U^*U`$ and $`(U^{-1})^* U^{-1}`$ in some order, where $U=C^{-1/2}A^g C^{1/2}$. This uses $M_k^\pm\ge C[\pm g]$.

We have $`\lambda(I+U^*U)\le gH+o(Q)`$. Indeed both the identity and $A^g$ contract from $C_w$ to $C_{w+g}$, hence

~~~math
   C_{w+g}\ \ge\ (C_w+C_w[g])/2,\qquad
   \lambda(C_{w+g})\le\lambda(B_{w+g})-nH\le Q+gH+o(Q)
~~~

by the two extreme starts and the width comparison used for (7). Use $\lambda(C_w)=Q+o(Q)$ and $`\det(I+UU^*)=\det(I+U^*U)`$. The same bound holds with the inverse since $|\det U|=1$. For the joint upper inputs, congruence with $U$ gives

~~~math
  \lambda(I+U^*U+(U^{-1})^*U^{-1})
     =\lambda(I+U^*U+(U^2)^*U^2)\ge 2gH
~~~

by exterior powers. The loss of additivity is therefore $o(Q)$. Adding both gains in (10) leaves minus log covolume at most $Q-2gH+o(Q)=o(Q)$. Apply (6) to the three norms together, with the reflected representation, to prove the last line of (5).

## Choosing one alphabet before the positions

For $1\le r\le h$, remove those $e\in E$ with $(1-A^r)e\in Y'$. Multiplication by $1-A^r$ is injective, and the image of $V_+$ satisfies $Rv=-A^{-r}v$. By (5) this removes at most $\exp(Q/4+o(Q))$ elements in total since $\ln n=o(Q)$. Set aside zero.

On the remaining nonzero elements join two distinct elements $e,f$ by an edge if either orientation gives one of the following conditions.

* $e-f\in Y$.
* $e-A^r f\in Y'$ for some $1\le r\le h$.

The first condition gives at most $|E|\exp(o(Q))$ edges because the differences are in $V_+$. For each $r$ the second gives at most $|Y'|$ edges by directness of $V_+$ and $A^r V_+$. Thus there are at most $\exp(Q/2+o(Q))$ edges. A graph on $v$ vertices with $e_0$ edges has an independent set of size at least $v^2/(2e_0+v)$ by taking vertices preceding all their neighbors in a random order and applying Cauchy–Schwarz. Adjoin zero to such a set to obtain $F$. We also discard any nonzero $e$ with $e$ or $-e$ in $Y$. There are at most $\exp(o(Q))$ such elements by (5), so (1) holds.

For a proposed equality of two strings at $\alpha$, take the last slot at which they differ. If both use the same shift or one omits this slot, the difference at its positive exponent $t$ is $A^t(e-f)$ for distinct $e,f\in F$, allowing one of them to be zero. In case of different shifts and two nonzero symbols it is, up to sign, $A^t(e-A^r f)$ where $t$ is the earlier exponent and $1\le r\le h$. All remaining terms have exponents at most $t-g$. This includes the negative powers of both strings in the second construction since $t\ge g$. Within any $g$ consecutive exponents there are at most four such terms, by spacing within each string and each sign of the exponents. Thus after multiplying the equality by $A^{g-t}$ the remaining terms give an element of $\mathcal L$. The first case would give $e-f\in Y$. The second would give $e-A^r f\in Y'$, which is excluded also for $e=f$ by the initial deletion. This proves injectivity in both constructions. Their finite-field versions follow by lifting. The phase strings lie in $V_+$, so their two copies at offsets zero and one are also direct. This completes Theorem 1.

## Counting the extra phases

For a support interval of exponent span $l\le 2N+4n$, the number of distinct native readings with integer coefficients bounded by $n^{10}$ in magnitude has log size at most

~~~math
                          lH+O(d\ln n)=lH+o(S).                       \tag{11}
~~~

Translate the interval to start at zero. Scale the values at each conjugate $z$ by $\max(1,|z|)^{-l}$. All scaled values have modulus polynomial in $n$. The nonzero integer norm of a difference forces separation at some embedding by at least $\exp(-lH/d)$. Partition the real coordinates, using one real and one imaginary coordinate per complex pair, into boxes of side $\exp(-lH/d)/2$. This proves (11).

For (3), suppose $f(x)=f(x^{-1})$. This equality lifts because $2s\le N$. Thus $f(\alpha)$ is fixed by $\tau$ and $Z_T+f(\alpha)Z_T$ is in $V_+$. Its sum with its own image under $A$ is direct and has a representation of span at most $2(T+s)+n+1$ with polynomial coefficients bounded by $n^{10}$. Apply (11), divide by two and reduce. This gives the first assertion since $NH\sim P_0$ and $S=o(P_0)$. If the two scalar values differ, their native counterparts differ. An equality between two sums would give $v+f(\alpha)w=0$ for $v,w\in V_+$ by lifting. Applying $R$ shows $v+f(\alpha^{-1})w=0$, forcing $w=v=0$. This proves directness.

For the sizes of the scalar sets in Theorem 2 use (11) on $[-s,s]$. The full set has log size at most $2sH+o(P_0)$ and its fixed part has log size at most $sH+o(P_0)$ by doubling with $A$ on the subspace fixed by $\tau$. For the converse put $s'=s-n-2$ and multiply $Z_{s'}$ by $\alpha^{-n}(1+\alpha)$. Its values are fixed by $\tau$ and have signed Laurent representations with coefficients bounded by $n^4$ and support in $[-s,s-1]$. They give $\exp(sH+o(P_0))$ distinct reductions by Theorem 1. Adding a copy shifted by one preserves the required support and coefficient bound and gives the square of their number by directness and lifting. All the scaling factors are nonzero on reduction by the order of $x$. This proves the counts. The two cases are intrinsic to the scalar since any two representations with the same value at $x$ coincide natively, hence also at $x^{-1}$.

Finally the upper bound of (2) follows by applying (3) to $c_s$ and also using $|Z_T|^2$. To see the lower bound when $s\ge g$, take all terms of $Z_T$ and, independently, just the terms of $c_s\cdot Z_T$ indexed by $i$ with $iG+s\ge T+g$. Use

~~~math
                      c_s c_{iG}=c_{iG+s}+c_{iG-s}.
~~~

This sum is direct. Indeed in a nontrivial relation take the largest top exponent $t=iG+s$ at which the extra symbols differ, if any. All other terms are at most $t-g$. For the same or smaller extra indices $j$ this follows from
$(jG+s)-|jG-s|=2\min(jG,s)\ge 2g$. Every $g$ consecutive exponents contain at most $12$ terms, counting both strings, because each of the six progressions $\pm iG,\ \pm iG\pm s$ has step $G$. Thus the leading difference belongs to $Y$, again impossible. The case of no extra difference follows from Theorem 1. All these comparisons lift because $2(T+s)\le N$. The number of extra slots is $\min(s,T)/G+O(1)$, which proves the lower bound. For $s<g$ the estimate from $Z_T$ alone suffices since $gH=o(P_0)$.

## Recovering the scalar as well

For the fixed $\gamma,\sigma$ of Theorem 2 write $Z=Z_T$. Let $\mathcal A$ be the set of all the scalars represented in (3) and let $\mathcal C$ be those with $f(x)=f(x^{-1})$. For sets $L,W$ write $`LW=\{\lambda w:\lambda\in L,w\in W\}`$ in this section.

**Theorem 3.** There is $`Z'\subseteq Z\setminus\{0\}`$ with $|Z'|=(1-o(1))|Z|$ such that at most $p^{o(1)}$ triples map to any one value under

~~~math
   (v,z,\lambda)\longmapsto v+\lambda z,\qquad
                 v\in Z,\quad z\in Z',\quad
                        \lambda\in\mathcal A\setminus\mathcal C.       \tag{12}
~~~

This holds for the very same $Z'$ simultaneously on every subset of scalars. In particular for $\gamma+\sigma=1/2$ we have

~~~math
      |Z+(\mathcal A\setminus\mathcal C)Z'|=p^{1-o(1)},\qquad
                        |Z+\mathcal C Z'|=p^{1/2+o(1)}.               \tag{13}
~~~

Moreover for each fixed $z\in Z'$ every output of $(v,\lambda)\mapsto v+\lambda z$ has at most $p^{o(1)}$ inverse images even on $Z\times\mathcal A$.

### Most inputs have large norm

Use all embeddings of $K=\mathbb Q(\alpha)$, counting complex pairs twice. Each native $v\in Z$ satisfies bounds $|\iota v|\le M_\iota$ with

~~~math
      M_\iota=n^{10}\max(1,|\iota\alpha|)^n
                            \max(|\iota\alpha|,|\iota\alpha|^{-1})^T,
        \qquad
      \sum_\iota\ln M_\iota=2TH+o(P_0).                              \tag{14}
~~~

This follows directly from the Laurent representations and (4). We record a packing observation. For elements of the ring of integers with embedding radii $r_\iota>0$, equal on complex pairs, lying in any one coset of an ideal of norm $J$, their number is at most

~~~math
          \exp\left(O(d)+\left(\sum_\iota\ln r_\iota-\ln J\right)_+\right).
                                                                         \tag{15}
~~~

Indeed distinct differences have absolute norm at least $J$. After dividing by the radii, separation in some coordinate is at least $(J/\prod r_\iota)^{1/d}$. Divide the real box into cubes of side half that separation as in (11).

For fixed $\epsilon>0$, group nonzero $v\in Z$ of log absolute norm below $2TH-\epsilon P_0$ by all the integers $\lfloor\ln(M_\iota/|\iota v|)\rfloor$. Their sum is $O(P_0)$ by integrality, so the number of groups is $\exp(o(P_0))$ by the binomial bound, since $d=o(P_0)$. In one group with labels $a_\iota$ the radii $r_\iota=M_\iota e^{-a_\iota}$ have log sum at most $2TH-\epsilon P_0+d$. Adding a copy of the group multiplied by $\alpha$ is direct by reflection and requires only a factor $1+|\iota\alpha|$ in these radii, at total log cost at most $d\ln 2+H$. Applying (15) with $J=1$ gives log count of the group at most $(TH-\epsilon P_0/2)_++O(d)$. Since $\ln|Z|\sim\gamma P_0$, the discarded fraction tends to zero. Let $\epsilon$ decrease sufficiently slowly to obtain $Z'$ on which every log absolute norm is at least $2TH-o(P_0)$.

### Counting the native divisors

All triples yielding one value of (12) have the same native total $y$ by the lifting bound. Fix $z$. Any two possible values of $v$ differ by an element of the ideal $(z)$ since the scalars are algebraic integers. Equations (14)–(15) and the norm bound on $Z'$ give at most $\exp(o(P_0))$ possibilities. Each choice then determines $\lambda$. This also proves the fixed-$`z`$ assertion.

If $\lambda\notin\mathcal C$, in the field we have

~~~math
                  0\ne y-Ry=(\lambda-\tau(\lambda))z.
~~~

Thus $(z)$ divides one fixed nonzero integral ideal, of log norm $O(P_0)$ by the Laurent bounds. There are $\exp(o(P_0))$ possible ideal divisors. Indeed at most $d\sqrt{P_0/d}=o(P_0)$ prime ideals lie above rational primes through $\sqrt{P_0/d}$. The number of distinct larger prime divisors is $O(P_0/\ln(P_0/d))=o(P_0)$. The exponents have sum $O(P_0)$, so the binomial bound again applies. Within each ideal the possible $z$ number at most $\exp(o(P_0))$ by (14)–(15). This proves (12).

For $\gamma+\sigma=1/2$, counting triples proves the first part of (13). For the second, the estimate in the first line of (3) works on the union over all scalars in $\mathcal C$ because all the native outputs lie in $V_+$ with the same span and coefficient bounds. This gives the upper bound. The fixed-$`z`$ assertion on $Z\times\mathcal C$ gives the matching lower bound.

These conclusions impose near-maximal growth for a sum with variable scalar even though the input sets have small additive doubling on a log scale. It remains open to exclude the configurations at small $\rho$.
