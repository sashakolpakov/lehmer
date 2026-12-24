# A bounded number of readings per position near binary capacity

Let $\beta$ be a nontorsion algebraic unit of log Mahler measure $H\to0$. For a matrix $E$ with $q$ rows and $n$ columns and entries in $`\{0,1\}`$, the readings of a binary input $x$ are

~~~math
                  \sum_{i\lt n} E_{ji}x_i\beta^i,\qquad 1\le j\le q.
~~~

Each row takes at most $\exp(nH+D\ln(20n))$ values for degree $D$, by [boxing the conjugates](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). Fix $\epsilon>0$ and a positive integer $A$. For every width $n$ and all sufficiently small $H$ the following hold, with constants depending only on $A,\epsilon$.

* If $qH\ge\ln 2+\epsilon$, there exists a matrix giving distinct readings on a set of at least $2^n\exp(-O(nH^A))$ binary inputs.
* If $qH\ge\ln 3+\epsilon$, there exists a matrix giving distinct readings on **every** binary input supported outside a single exceptional set of $O(nH^A)$ positions.

In each assertion every column has the same bounded number of nonzero entries, independent of $q,n,H$. Thus even if $q$ grows like $1/H$, every bit contributes to only a bounded number of sums. This supplements the [erasure estimates with dense columns](independent-signs-and-a-common-transversal-after-row-erasures.md). We require all the chosen rows here. The conclusions transfer unchanged to prime reductions preserving the ternary zero relations. They do not imply that such small $H$ exist.

## A bound with arbitrary coefficients on the sites

Fix $\tau>0$ and $c>\ln(1+\tau)$, and take $Q=\lceil c/H\rceil$. For independent Haar characters $`\chi_j`$ of the additive group $\mathbb Z[\beta]$ put $`C_{ij}=\Re\chi_j(\beta^i)`$. At each position let $`W_i`$ be the mean of $`\prod_{j\in S} C_{ij}`$ over uniform $d$-subsets of the $Q$ rows. Given $a>0$, a fixed sufficiently large $d=d(a,c,\tau)$ ensures that for every $`0\le u_i\le\tau`$,

~~~math
               \mathbb E\prod_{i\lt n}(1+u_i|W_i|)
                   \le \exp\left(a\sum_{i\lt n}u_i\right).             \tag{1}
~~~

Indeed Maclaurin's inequality bounds $`|W_i|`$ by $`(Q^{-1}\sum_j|C_{ij}|)^d`$. Put $k=\lfloor1/H\rfloor$ and $l=kH$. Use the [Hölder and Gaussian comparison proving (3)](../2026-12-18/the-sparse-moment-transition-for-growing-numbers-of-signings.md#an-estimate-for-one-residue-class-at-a-time) with these $k,l$. Explicitly, take $b=ke$ with $e=[\mathbb Q(\beta):\mathbb Q(\beta^b)]$, grouping residues modulo $b$ into $k$ batches of $e$ consecutive residues. Apply Hölder with exponent $k$ across batches. In any one batch, for any nonnegative integer powers $`m_{ij}`$ the comparison gives

~~~math
    \mathbb E\prod_{i,j}|C_{ij}|^{m_{ij}}\le\prod_{i,j} B(m_{ij}),
 \quad B(0)=1,\qquad
    B(v)=e^{-l}\sum_{t\in\mathbb Z}e^{-\pi^2 v e^{-2l}t^2/2}
                                  \quad(v\ge1).
~~~

Here $i$ runs over sites in the batch. This applies the periodic Gaussian bound independently to each character, dropping the denominator of the Poisson formula. We have $`B(1)<0.9`$ for small $H$ by Poisson summation since $l\to1$. In particular $B$ decreases weakly.

In the expansion of the $k$-th power at one site, the term of degree $m$ in $`u_i`$ allocates $dm$ independent uniform choices to the $Q$ rows. For the resulting counts $`M_j`$,

~~~math
        \mathbb E\prod_j B(M_j)
          \le (\mathbb E B(X_m))^Q,\qquad
                X_m\sim\mathop{\mathrm{Bin}}(dm,1/Q).
~~~

In fact conditioning on $`M_1`$, the conditional expectation of the remaining product increases weakly with $`M_1`$ by coupling the remaining choices. Its covariance with $`B(M_1)`$ is nonpositive. Repeat with the remaining coordinates, keeping previously removed categories as unused outcomes.

It follows that the left side of (1) is at most $`\prod_i T(u_i)^{1/k}`$, where

~~~math
        T(u)=\sum_{m=0}^k\binom km u^m(\mathbb E B(X_m))^Q.
~~~

For $1\le m\le k/\sqrt d$ the last factor is at most $`\exp(-c_1\min(dm,Q))\le\exp(-c_2\sqrt d\,m)`$, since $`\Pr(X_m>0)\ge1-e^{-dm/Q}`$ and $Q/k\to c$. For larger $m$, the mean of $`X_m`$ is at least a positive constant times $\sqrt d$. Hence uniformly $`\mathbb E B(X_m)\le e^{-l}+o_d(1)`$ by concentration and the Gaussian series, with error tending to zero as $d$ increases. Choosing $d$ large, the latter range contributes at most

~~~math
     ku(1+\tau)^{k-1}(e^{-l}+o_d(1))^Q\le ku e^{-c_3 k}
~~~

for some $`c_3>0`$, by the strict gap in $c$. Including $m=0$ the first range contributes at most $`\exp(ku e^{-c_2\sqrt d})`$. This proves (1).

### Complex averages

The same bound (1) holds when $`W_i`$ is the mean of $`\prod_{j\in S}\chi_j(\beta^i)`$, now complex. Indeed first allow $d$ independent draws with replacement, giving $`W_i=U_i^d`$ for $`U_i=Q^{-1}\sum_j\chi_j(\beta^i)`$. In the moment of degree $m\ge1$ use

~~~math
     |U_i|^{dm}\le C\sqrt{dm}
       \int_0^{2\pi}
        \left(\frac1Q\sum_j|\Re(e^{\mathrm i\theta}\chi_j(\beta^i))|\right)^{dm}
                 \frac{d\theta}{2\pi}.
~~~

This follows by moving the sum inside the absolute value and integrating within $1/\sqrt{dm}$ of alignment. Use separate angles at different sites. The same Gaussian comparison holds at every choice of offsets since the periodic Gaussian majorants are simply translated and taking absolute values of their Fourier coefficients restores the unshifted bound. In the first range of $m$ the extra factor $C\sqrt{dm}$ is absorbed by halving $`c_2`$ for large $d$. In the second range $C\sqrt{dk}$ is absorbed by halving $`c_3`$ for fixed $d$ and large $k$. Obtain (1) with $a/2$ in place of $a$. Conditioning the draws to be distinct changes $`W_i`$ by at most $d(d-1)/Q$, using twice the probability of a repetition. This costs at most $`\exp((d(d-1)/Q)\sum_i u_i)`$ and proves (1) as stated for the complex averages.

## A pair of additional rows at each stage

Fix $\tau>0$ with $qH\ge\ln(1+\tau)+\epsilon/2$. Use (1) with $c=\ln(1+\tau)+\epsilon/4$. Reserve $A$ pairs of disjoint batches of size $s=\lfloor\epsilon/(16AH)\rfloor$ each, outside the $Q$ main rows. This fits for small $H$. Leave any unused rows zero.

Independently at each position choose a uniform $d$-subset of the main rows and one uniform row in each reserved batch, independently between batches. Put ones in all selected entries. Use the complex version of $`W_i`$. For any batch of size $s$ define $`D_i=s^{-1}\sum_j \chi_j(\beta^i)`$ using its rows. Let $`D_{ri},D'_{ri}`$ refer to the two batches of pair $r$. Define

~~~math
   V(E)=\sum_{v\in\{0,\pm1\}^n:\ \sum_i E_{ji}v_i\beta^i=0\ \forall j}
               (\tau/2)^{|\mathrm{supp}\,v|}.
~~~

Fourier inversion followed by averaging the choices gives

~~~math
    \mathbb E_E V(E)
       =\mathbb E_\chi\prod_i
                \left(1+\tau\Re\left(W_i\prod_{r=1}^A D_{ri}D'_{ri}\right)\right)
       \le\mathbb E_\chi\exp\left(a\tau\sum_i
                           \prod_{r=1}^A |D_{ri}D'_{ri}|\right) .     \tag{2}
~~~

For the inequality take absolute values and use (1) conditional on the reserved batches.

For one reserved batch and $`0\le b_i\le1`$, take $`Y_i=\Re D_i`$ for all sites or $`Y_i=\Im D_i`$ for all sites. Uniformly in sufficiently small $v\ge0$,

~~~math
       \mathbb E\exp(v\sum_i b_i Y_i^2)
          \le\mathbb E\prod_i\cosh(2\sqrt{v b_i} Y_i)
          \le\exp\left(Cv\sum_i b_i/s\right).
~~~

Indeed $e^x\le 1+2x$ on $[0,1]$. Expand the hyperbolic cosines using independent fair signs. Conditional on these signs the integrals separate over the $s$ characters and the [quadratic estimate (1)](quadratic-exponential-moments-by-reinserting-pairs.md) applies to coefficients of size $`2\sqrt{v b_i}/s`$, provided $2\sqrt v/s$ is below a small absolute multiple of $H$. This allows a fixed $v$ since $sH$ stays bounded below. The same upper bound holds with $`|D_iD'_i|`$ by the arithmetic-geometric mean inequality and independence.

Here one first passes from $`Y_i^2`$ to $`|D_i|^2`$ by Cauchy–Schwarz on the real and imaginary parts at parameter $2v$, increasing the absolute constant. Choose $a$ small enough for $v=a\tau$ and integrate one reserved pair at a time in (2), each time using the other factors as $`b_i`$. This replaces $v$ by $Cv/s$ at each stage. Hence $`\ln\mathbb E_E V(E)\ll nH^A`$.

For the first assertion take $\tau=1$. For a fixed matrix the number of ordered binary pairs agreeing in all rows is $2^n V(E)$, by choosing the bits off the support of the difference freely. Cauchy–Schwarz for a matrix with $V(E)$ at most its mean gives the result. For the second take $\tau>2$ close enough to two. The union of supports of a maximal disjoint family of nonempty returning words has size at most $\ln V(E)/\ln(\tau/2)$, since summing the disjoint words gives another return. Remove that union for a matrix with $V(E)$ at most its mean.

## Disjoint groups of powers in one list

Set $w=\lceil D\ln(2qn)/H\rceil$ and $N=q(n+w)$. Place row $j$ at offset $(j-1)(n+w)$ in the list of the first $N$ powers. For each column $i$ use the sum of the powers at the positions occupied by its ones. These are disjoint groups, all of the same bounded size.

Two binary inputs give the same sum of these group values precisely when they agree in all the original readings. Indeed let $`P_j(X)`$ be the row difference polynomial, of degree below $n$ with coefficients in $`\{0,1,-1\}`$. If the combined difference vanishes but some row difference is nonzero, let $P$ be the first polynomial nonzero at $\beta$. At each conjugate $z$ of modulus below one the equation with the remaining rows gives $`|P(z)|\le qn|z|^{n+w}`$. At every other conjugate $`|P(z)|\le n|z|^n`$. Since the logs of the contracting moduli sum to $-H$, the absolute norm of $P(\beta)$ is at most $`(qn)^D e^{-wH}<1`$, impossible for a nonzero algebraic integer.

Take $q=\lceil(c+\epsilon)/H\rceil$ for $c=\ln 2$ or $\ln 3$ and $n$ large enough that $D\ln(2qn)=o(nH)$. The number of groups is then $(1+o(1))NH/(c+\epsilon)$. At $c=\ln 2$ their ordinary subset sums have log count at least $n(\ln 2-O(H^A))$. At $c=\ln 3$ discarding $O(nH^A)$ groups leaves all subset sums distinct. The same statements hold for groups of consecutive-list powers in a prime cycle on any reduction preserving binary sums through width $N$.

In particular, for each fixed $`0<\delta<1`$ a mask of $`O_\delta(NH)`$ individual positions retains at least a fraction $1-\delta$ of the log count of **all** binary sums at these widths. Take the union of the groups at $c=\ln 2$ with $A=1$ and $\epsilon$ small enough that $c/(c+\epsilon)>1-\delta$. The full log count is at most $NH+D\ln(20N)=(1+o(1))NH$ and the mask includes every union of entire groups among its subsets.
