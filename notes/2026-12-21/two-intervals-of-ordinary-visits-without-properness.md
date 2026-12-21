# Two intervals of ordinary visits without properness

## A loss in the exponent with arbitrary digit collisions

Let $p$ be prime, $x\in\mathbb F_p^\times$, $m\ge1$, $B\ge2$ integers, and assume

~~~math
                     \varphi(\mathop{\mathrm{ord}}_p(x))>4m.
~~~

In particular this holds for $`\mathop{\mathrm{ord}}_p(x)\ge m^3`$ and all sufficiently large $m$. At positions $0,\ldots,m-1$ use

~~~math
  A=\left\{\sum a_i x^i: 0\le a_i\lt B,\ a_i\in\mathbb Z\right\},
       \qquad D=A-A,\qquad W_r=\bigcap_{j=0}^r x^{-j}D .
~~~

Thus $A$ is the sum of $B-1$ ordinary binary subset sum sets. No box of digits is required to have unique readings. Write $`H_*`$ for the infimum of log Mahler measures of nontorsion algebraic units.

**Theorem.** For every integer $r\ge0$, put $q=2+\ln B+r/m$ and $M=m\ln B$. With an absolute $C$,

~~~math
 \boxed{\displaystyle
       \ln|W_r|\le
       \max\left\{Cm,\ M-\frac{rH_*}{3}+Cm\ln q,
                           \ \frac{3M-\ln p}{2}+Cm\ln q\right\}.}      \tag{1}
~~~

The third term takes account of possible saturation modulo $p$. For example if $x=B$ modulo $p$ and $B^m\ge p$, the digit set is already the entire field. The [bound with properness](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings) has a sharper height coefficient and error under its additional injectivity hypothesis.

Only a short list of visits is needed in (1). For $r\ge 2m$ put $a=\lceil m/q\rceil$. In each of the two intervals $[0,m]$ and $[m,2m]$ take steps of size $a$ starting at the left endpoint, using a shorter last step if necessary. Continue in the same way from $2m$ to $r$. The theorem holds for residues required to visit $D$ at just these $O(q^2)$ specified times. In particular, the number of tests is bounded independently of $m$ for fixed digit size and fixed $r/m$.

For the [finite list of prime cycles](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings), one can now drop the properness condition. For instance take $m=n$, $B=2^k$ with $1\le k=k(n)\le n$ tending to infinity arbitrarily slowly, and $r=nk$. Then

~~~math
             \frac{\log_2|W_{nk}|}{nk}
                   \le 1-\frac{H_*}{3\ln 2}
                              +O\left(\frac{\ln(2+k)}k\right).       \tag{2}
~~~

If $`H_*=0`$, allowing $n-\lfloor\sqrt n\rfloor\le m\le n$ gives examples attaining limiting exponent one even with properness by the cited theorem, which has a simultaneous lower construction. Thus a fixed positive loss on that narrow range, even at arbitrarily large $n$, would still prove the gap. Formula (1) also gives a bound $\exp(O(m))$ independent of $k$ at $r=cmk$ for fixed $c$ with $`cH_*>3\ln 2`$ and $\ln p\ge 4m\ln B$, once $k$ is sufficiently large depending on the margin and $c$. No positive lower bound on $`H_*`$ is assumed or proved here.

## Counting short vectors at a threshold

We use the following lattice facts in Euclidean spaces with the norm specified each time. Determinants mean covolumes in the span, with determinant one at rank zero. A lattice is weakly stable if all sublattices have determinant at least one. For a weakly stable lattice $\Gamma$ in dimension $j$, the [reverse Minkowski estimate of Letwin, Reis and Rothvoss, Corollary 4.4, (4.6)](https://arxiv.org/pdf/2610.29238#page=19) gives

~~~math
      \sum_{v\in\Gamma} e^{-\pi t^2\|v\|^2}
                   \le (1-e^{-t^2/(2e)})^{-j}
                                \qquad(t>0).                          \tag{3}
~~~

The same bound holds on translates inside the span by the Fourier series of a periodized Gaussian.

In any lattice $L$ choose a greatest-rank sublattice $J$ of minimum determinant, and write $\delta=\det J$. Existence follows by discreteness of exterior powers. The minimizer is saturated in $L$. Its orthogonal quotients by primitive sublattices have determinant at most one by testing their kernels. The projection of $L$ off $J$ has all positive-rank subdeterminants strictly greater than one by lifting and using the rank rule. In particular this projection and the dual of $J$ in its span are weakly stable. It follows that

~~~math
                  \sum_{z\in L}e^{-\pi\|z\|^2}
                            \le 7^{\mathop{\mathrm{rank}}L}/\delta .     \tag{4}
~~~

Indeed sum first over the fibers parallel to $J$, using Poisson summation there and (3) on the dual, then apply (3) to the projection.

Every linear contraction sending one such lattice into another sends the first minimizer into the second. Its image after projection off the second minimizer is a contraction of a quotient of the first minimizer and hence must have rank zero. This proves the assertion by saturation. It also proves uniqueness in the greatest-rank rule. See the [width comparison for minimizing lattices](the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension).

## A bound on the cost at a longer width

It suffices to consider $r\ge 2m$, since otherwise $|D|\le(2B)^m$ and $`H_*<\ln 2`$ by the golden ratio. Let $W$ impose just the tests in the theorem and put $S=\ln|W|$. Use the scale

~~~math
               s=\lceil B q^3\rceil,\qquad K=m+a-1 .
~~~

For a width $j$ take the kernel $\Lambda_j$ of evaluation at $x$ on integer words of length $j$. Let $N_j$ be the greatest-rank minimizer in this kernel with norm $`\|\cdot\|_2/s`$. In the original coefficient metric write

~~~math
       k_j=j-\mathop{\mathrm{rank}}N_j,\qquad
       C_j=\ln\det N_j+k_j\ln s .
~~~

Thus the scaled minimum determinant is $\exp(C_j-j\ln s)$.

For every $j\le m+2K$ we claim

~~~math
                      C_j\le 3 M-2S+O(m\ln q).                       \tag{5}
~~~

First, let $U_j$ be the set of readings in width $j$ with digits $0,\ldots,s-1$. By (4) each fiber of the digit map has size at most $e^{O(j)}\exp(j\ln s-C_j)$, by subtracting one of its words and using radius $\sqrt j$ in the scaled metric. Hence $C_j\le \ln|U_j|+O(j)$.

Pad to width $3m+2(a-1)$ and choose one representative per value in $U_j$. Split it into three blocks of length $m$ and the last $2(a-1)$ positions. If the three block readings are $z_0,z_1,z_2$, replace them using two independent $u_1,u_2\in W$ by

~~~math
       (z_0-x^m u_1-x^{2m}u_2,\ z_1+u_1,\ z_2+u_2).
~~~

Keep the last positions unchanged. Recombining at the original offsets recovers the original reading, hence its chosen word and then both $u_i$. Each new block has representatives in a digit interval of length at most $s+4B$, since the visits at $0,m,2m$ were included. Consequently

~~~math
                 |U_j|\,|W|^2\le (s+4B)^{3m}s^{2(a-1)} .
~~~

Now $a-1\le m/q$ and $\ln s=\ln B+O(\ln q)$, which proves (5).

If the right hand bound in (5), with a fixed sufficiently large implicit constant, is at least $\ln p$, the third alternative of (1) follows. We may therefore assume $C_j<\ln p$ throughout these widths. Then every $N_j$ is saturated even in $\mathbb Z^j$. Indeed the index in its ambient saturation is one or $p$, by saturation in the modular kernel, and index $p$ would give $\det N_j\ge p$.

## From short jumps to a single polynomial

The successive observation times are $0=t_0<\cdots<t_l=r$. Write $a_i=t_{i+1}-t_i\le a$, so $l\le 3+r/a\ll q^2$. Choose for each $y\in W$ a word $u_i$ at each visit representing $x^{t_i}y$, of degree below $m$ and digits of magnitude less than $B$. The polynomials

~~~math
                         X^{a_i}u_i-u_{i+1}                           \tag{6}
~~~

belong to $\Lambda_{m+a}$ and have coefficient norm at most $2B\sqrt m$.

Here is an estimate applicable in any width $m+a\le j\le m+2K$. Record only the orthogonal projections of (6) off $N_j$, using padding to width $j$. The number of possible records over **all** jumps has logarithm $O(m)$. Indeed the scaled projected lattice is weakly stable and each vector has scaled norm at most $2\sqrt m/q^3$. By (3) with $t=q$ the log count for one jump is at most

~~~math
     4\pi m/q^4-j\ln(1-e^{-q^2/(2e)})\ll m/q^2
~~~

since $j\le m+2K\le4m$. Multiply the counts over $l$ jumps.

If $N_{m+a}=0$, use this estimate with $j=m+a$. A record then gives the whole list of polynomials (6). Subtract any two tuples with the same record. Their first-word difference shifts literally by $X^r$ to a word of degree below $m$, hence is zero. Thus $S\ll m$, as required.

Suppose $N_{m+a}\ne0$. Then $k_{m+a}\le K$. The contractions given by padding and shifting imply $N_i+XN_i\subseteq N_{i+1}$. Ranks increase by at least one from this point by the largest degree, so codimensions are nonincreasing. They remain positive since $C_i<\ln p$ and $N_i$ is saturated. There is thus a tie $k_{w-1}=k_w=d$ for

~~~math
               m+K+1\le w\le m+2K,\qquad 1\le d\le K .
~~~

Indeed there are $K$ transitions starting at $m+K$. At a tie $N_w$ is the full lattice of fitting multiples of a primitive integral polynomial $F$ of degree $d$, with $F(0)\ne0$ and $F(x)=0$ modulo $p$.

For clarity, the rational span at $w-1$ uses both extreme positions, since shifting either way into an unused end would give another minimizing lattice. The span plus its shift has dimension just one larger and equals the span at $w$. Thus any vector of degree below $w-2$ in the first span shifts back into that span, by comparison of top coefficients. The consecutive shifts of a primitive element of smallest degree therefore span the whole space by elimination of leading terms. One last shift gives the span at $w$. Ambient saturation and Gauss's lemma give the lattice assertion. With $f_F(w)$ the log covolume of fitting multiples, we have

~~~math
                        f_F(w)+d\ln s=C_w .                          \tag{7}
~~~

Use the projection record at this $w$ and take a largest fiber. Subtract one fixed tuple from all tuples. The resulting first words have distinct readings and their classes $z$ in $V=\mathbb Q[X]/(F)$ satisfy

~~~math
             z,\ T^r z\text{ have representatives of width }m
                       \text{ and norm at most }2B\sqrt m ,           \tag{8}
~~~

where $T$ is multiplication by $X$. Indeed all differences of (6) vanish modulo $F$. This uses exact relations inside a single fiber and loses only $O(m)$ in log size. The size of the family in (8) is at least $\exp(S-O(m))$.

## The second rank tie costs no extra width

For $m\le i\le w$ let $\mathcal O_i$ denote the lattice of classes of integral words of width $i$ in $V$. Give its real span the quotient norm $`\|\cdot\|_i`$ from width $i$. When $i\ge d$ the lattice is full rank with determinant $e^{-f_F(i)}$ by basis completion, since the integral kernel consists of the fitting multiples of $F$. Below $d$ the norm is the original coefficient norm. Evaluation modulo $p$ on these lattice classes is well-defined by Gauss's lemma, even if $F$ is not monic.

On the lattice

~~~math
        L_i=\{z\in\mathcal O_i:T^rz\in\mathcal O_i\}
~~~

use the norm

~~~math
             |z|_i^2=(\|z\|_i^2+\|T^r z\|_i^2)/s^2 .
~~~

Here $L_i$ has full rank by clearing denominators when $i\ge d$, and may have smaller rank otherwise. Let $J_i$ be the greatest-rank lattice of minimum determinant $\delta_i$ here. Since $1,T$ are contractions into the next width, $J_i+TJ_i\subseteq J_{i+1}$ and $\delta_i\ge\delta_{i+1}$. We have $w-m\ge K+1\ge d+1$ transitions, so there is $m\le i<w$ for which the ranks at $i,i+1$ agree. Write $U$ for the common rational span. It is $T$-invariant and contains $J_m$. In fact a nonzero such $U$ cannot occur below $d$, since one could shift a polynomial of degree below $i$ until it first reaches degree $i<d$.

All points in (8) lie in $L_m$ and have $|z|_m^2\le8m$. If $J_m$ reads zero modulo $p$, distinct readings give distinct projections off $J_m$. By (3) in the weakly stable projection this gives $S\ll m$. Otherwise $U$ is nonzero and $i\ge d$. By the ideal correspondence it is the space of multiples in $V$ of a primitive divisor $E$ of $F$. Then $E(x)\ne0$, since if $E(x)=0$ every integral representative of a class in $U$ would read zero by Gauss's lemma. Put $R=F/E$ with positive leading coefficient $a_R$ and degree $j=d-\deg E$. Then $R(x)=0$, and

~~~math
                             \ln M(R)\ge H_* .
~~~

Indeed no cyclotomic polynomial of degree at most $d$ can vanish at $x$. For an index prime to $p$ such a root has order equal to that index. Removing powers of $p$ from an index leaves the same roots modulo $p$ and does not increase the totient. Hence a factor vanishing at $x$ has a nontorsion root, and primitive nonunits have log measure at least $\ln2$.

In the single quotient norm at width $i$, the lattice $\mathcal O_i\cap U$ has determinant $\exp(f_E(i)-f_F(i))$. Its orthogonal quotient from $\mathcal O_i$ is the lattice of classes modulo $E$ with the width-$`i`$ norm. We also have

~~~math
                   [\mathcal O_i\cap U:J_i]\ge a_R^r .               \tag{9}
~~~

Here is the [denominator argument](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#paying-for-every-expanding-root-and-for-denominators). In a basis of $\mathcal O_i\cap U$ let $C$ have columns a basis of $J_i$ and let $Z$ represent $T^r|_U$. Both $C$ and $ZC$ are integral. The characteristic polynomial of $T|_U$ is $R/a_R$ by multiplication by $E$ from the quotient by $R$. The polynomial $`a_R^r\det(YI-Z)=\mathop{\mathrm{Res}}_X(R(X),Y-X^r)`$ is primitive. Indeed up to sign the resultant is the product of $R$ on all roots of $X^r-Y$. Modulo any prime these roots are transcendental over the finite field and $R$ remains a nonzero polynomial. Since $\det(C)\det(YI-Z)$ is integral, (9) follows.

Finally the pair norm multiplies single volumes on $U$ by $s^{-j}\prod_b\sqrt{1+\sigma_b^2}$ with $\sigma_b$ the singular values of $T^r|_U$. By the norm on exterior powers, the product of the largest $k$ singular values dominates the product of the largest $k$ eigenvalue moduli. Take $k$ equal to the number of expanding eigenvalues with multiplicity. Together with (9) this gives

~~~math
 \begin{aligned}
     -\ln\delta_m
        &\le -\ln\delta_i
        \\ &\le f_F(i)-f_E(i)+j\ln s-r\ln M(R)
        \\ &\le C_w-rH_* .
 \end{aligned} \tag{10}
~~~

For the last line use $f_E(i)\ge0$, $j\le d$ and $f_F(i)\le f_F(w)$ by appending shifts. Each new orthogonal length is at least the absolute leading coefficient. Thus the second tie has used only widths already covered by (7).

Apply (4) to $L_m$ with its pair norm. From (8), (10) and (5),

~~~math
                  S\le C_w-rH_*+O(m)
                       \le 3M-2S-rH_*+O(m\ln q).
~~~

Moving the last $2S$ to the left proves the remaining alternative of (1). The proof used a single fiber of visits and did not assume that a short transition is unique at the outset.

## What is forced at the original multiplier

Let $A^{[3m]}$ use the same digits as $A$ on the first $3m$ powers. For $r\ge2m$ take $S$ as above. If

~~~math
         S>Cm,\qquad \ln |A^{[3m]}|<\ln p-Cm\ln q
~~~

for a sufficiently large absolute $C$, there is an irreducible nontorsion factor $P$ at the **same** multiplier satisfying

~~~math
   \boxed{\begin{aligned}
      P(x)&=0\pmod p,\qquad \deg P\le m+\lceil m/q\rceil-1,
      \\ r\ln M(P)&\le \ln |A^{[3m]}|-S+O(m\ln q).
   \end{aligned}}                                                    \tag{11}
~~~

Indeed at every width used in (5) we have $C_j\le\ln|A^{[3m]}|+O(m\ln q)$. To see this, reduce the first $3m$ digits of a padded word of $U_j$ modulo $B$, and record their integer quotients separately, along with the last $2(a-1)$ digits. These records cost at most $3m\ln\lceil s/B\rceil+2(a-1)\ln s\ll m\ln q$. Thus all the saturation arguments apply. The alternatives $S\ll m$ are excluded, and (10) applies with $\ln M(R)$ in place of $`H_*`$. Take a primitive irreducible factor of $R$ vanishing at $x$ and use $\deg R\le d\le K$. This proves (11). When the right hand bound for $\ln M(P)$ is smaller than $\ln2$, $P$ can be taken monic with unit constant term.
