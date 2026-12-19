# Prime residue losses from congruent polynomial readings

A list of $s$ polynomial readings of degree $d$ gives an ordinary binary sum in a lattice of rank $sd$. Keeping only every $`q`$th digit loses at least $sd(\ln q-\ln 2)$ in log count at sufficient width. When the reading polynomials coincide modulo the prime $q$, a second lower bound grows quadratically in the length of the list. This happens on every chain of powers $1,q,q^2,\ldots$ that preserves degree. There is also a common finite quotient of the unrotated readings and the nonconstant Fourier modes.

## A bound for every list

Let $A$ be a monic integer polynomial of degree $g$ and constant coefficient $\pm1$. Write $\theta=X\bmod A$ in $\mathcal O=\mathbb Z[X]/(A)$. Put

~~~math
 B_n=\left\{\sum_{k=0}^{n-1}b_k\theta^k:b_k\in\{0,1\}\right\},\qquad
 R_a=\left\{\sum_{\substack{0\le k\lt n\\k\equiv a\bmod q}}
                              b_k\theta^k:b_k\in\{0,1\}\right\}.
~~~

Define $D_q(A,n)=\ln|B_n|-\ln|R_0|$. This is the loss in the [ordinary rank test](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#simultaneous-lists-of-strides) when the distinct irreducible factors of the squarefree polynomial $A$ are the minimal polynomials at the specified readings and equalities lift. In that case two words agree in all readings precisely when their difference is a multiple of $A$.

For any integer $q\ge2$ with $(q-1)g\le n$ we have

~~~math
 D_q(A,n)\ \ge
 \ g\ln q-\frac{(q-1)g+q\lceil n/q\rceil-n}{q}\ln 2 .                  \tag{1}
~~~

In particular for $M\to\infty$ with $(M-1)g\le n$ the sum over primes $q\le M$ is $\gg gM$ by [the elementary prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides).

To see (1), reserve $q-1$ consecutive blocks of length $g$ at the end. Each block provides a binary cube in a lattice basis because $\theta$ is a unit. In any such basis the Brunn–Minkowski inequality on unions of half-open unit cells gives

~~~math
 |U+V+\{0,1\}^g|^{1/g}\ \ge\ |U|^{1/g}+|V|^{1/g}
~~~

for nonempty finite lattice sets. Indeed $[0,1)^g+[0,1)^g$ is the union of the indicated $2^g$ cells. Start with the $q$ remaining residue supports $R'_a$ as leaves of a binary tree. Add the two child sets and one fresh reserved cube at each internal node. All digits used at a node come from disjoint positions, so the root is exactly $B_n$. Thus

~~~math
 |B_n|^{1/g}\ge\sum_a |R'_a|^{1/g}
                  \ge q\left(\prod_a |R'_a|\right)^{1/(qg)} .
~~~

The sum of the log counts loses at most $(q-1)g\ln 2$ from reserving digits. Before reservation each $R_a$ has the same size as $R_0$ or uses one fewer digit, up to multiplication by a unit. Exactly $q\lceil n/q\rceil-n$ rows have one fewer digit. This proves (1).

## A quotient for a prime stride

Suppose $q$ is prime and

~~~math
 A=\prod_{i=1}^s P_i,\qquad
 \deg P_i=d,\qquad P_i\equiv P_1\pmod q,\qquad g=sd,
~~~

with monic integral $P_i$. No distinctness or separability modulo $q$ is required. Put $r=\lfloor n/g\rfloor$ and for any positive integers $e,r$ let

~~~math
 \delta(e,r)=\ln\left(1+2\sum_{k\ge1}\exp(-2rk^2/e^2)\right).
~~~

For $s\ge2$ and $n\ge g$,

~~~math
 \boxed{\displaystyle
 D_q(A,n)\ge d\binom{s}{2}\ln q-g\,\delta(q^{2s-2},r).}              \tag{2}
~~~

There is also a bound for long lists. For every integer $a\ge1$, with $b=\lfloor(s-1)/q\rfloor$,

~~~math
 D_q(A,n)\ge d\ln q\sum_{j=0}^{s-1}\min\{a,(j-b)_+\}
                        -g\,\delta(q^a,r).                            \tag{3}
~~~

Here $u_+=\max(u,0)$. For $s\ge2$ the sum is $\gg s\min(a,s)$ uniformly in $q$. Thus a fixed exponent $q^a$ gives a lower bound proportional to $s$ even when $s$ is far larger than $\ln r$.

### From a finite quotient to an ordinary count

For any finite additive quotient $\pi:\mathcal O\to G$ of exponent dividing $e$, use independent fair bits on any interval of $n$ consecutive powers. With $U$ their sum, we have

~~~math
 -\ln\max_z\Pr(\pi U=z)\ge\ln|G|-g\,\delta(e,r).                       \tag{4}
~~~

Indeed take $r$ disjoint consecutive full blocks of length $g$. For a character $\chi:G\to\mathbb R/\mathbb Z$ the absolute Fourier coefficient of a block is the product of $|\cos(\pi t)|$ at the $g$ character readings $t$. These readings belong to $e^{-1}\mathbb Z/\mathbb Z$ and determine the character since the block is a basis. Hence the sum over characters of the $`r`$th powers of the absolute coefficients of that block is at most

~~~math
 \left(\sum_{h=0}^{e-1}|\cos(\pi h/e)|^r\right)^g
                                  \le \exp(g\,\delta(e,r)).
~~~

The last bound uses $`|\cos(\pi t)|\le \exp(-2\|t\|_{\mathbb R/\mathbb Z}^2)`$. Use Hölder over the $r$ blocks in Fourier inversion and bound all remaining factors by one. This proves (4).

If $\pi$ kills the additive subgroup $\mathbb Z[\theta^q]$, then $D_q(A,n)\ge\ln|\pi B_n|$. Indeed every projected value has a representative using **only** positions outside residue zero, since removing the other digits preserves its projection. Add the entire set $R_0$ to each of these representatives. Each translate lies in $B_n$ and the translates for different representatives are disjoint. Thus the right side of (4) is a lower bound for $D_q(A,n)$ in this case.

### The filtration

Let $J=(q,P_1(\theta))$ in $\mathcal O$, and $H_k=\prod_{i=1}^k P_i(\theta)$ with $H_0=1$. For integers $c\ge0$,

~~~math
 J^c=\bigoplus_{\substack{0\le k\lt s\\0\le t\lt d}}
              q^{(c-k)_+}\mathbb Z H_k\theta^t,\qquad
 \ln|\mathcal O/J^c|=d\ln q\sum_{k=0}^{s-1}(c-k)_+.                   \tag{5}
~~~

The displayed generators without the powers of $q$ form a triangular basis. The right side of the first formula is an ideal, by writing $\theta^d H_k$ as $H_{k+1}$ plus lower terms times $H_k$, with $H_s=0$. Both multiplication by $q$ and multiplication by $P_1(\theta)=P_{k+1}(\theta)+q C_k(\theta)$ send the indicated lattice at $c$ into the one at $c+1$. The reverse inclusion follows from $H_k\in J^k$. In particular $J^c\subseteq q^{(c-s+1)_+}\mathcal O$.

For monic $P$ let $P^{[q]}$ have as roots the $`q`$th powers of its roots with multiplicities. It is integral by symmetry and $P^{[q]}\equiv P\bmod q$ by Frobenius. Put $C=P_1^{[q]}$. We have

~~~math
 C(X^q)=P_1(X)D_1(X),\qquad D_1(X)\equiv P_1(X)^{q-1}\pmod q .
~~~

Both factors at $\theta$ belong to $J$. The additive subgroup $\mathbb Z[\theta^q]$ is generated by

~~~math
       \theta^{qt} C(\theta^q)^j,\qquad 0\le t\lt d,\quad 0\le j\lt s.
~~~

In fact $A^{[q]}(\theta^q)=0$ and the polynomials in this basis are monic in consecutive degrees in the variable $\theta^q$. Modulo $J^c$ each generator has additive order dividing $q^{(c-2j)_+}$. Hence the quotient by $J^c+\mathbb Z[\theta^q]$ has log size at least

~~~math
   d\ln q\sum_{j=0}^{s-1}\left((c-j)_+-(c-2j)_+\right).
~~~

Take $c=2s-2$ and use (4) to obtain (2).

For (3), use $q^a\mathcal O+\mathbb Z[\theta^q]$ instead. Modulo $q$, $C(\theta^q)$ equals $P_1(\theta)^q$. Expanding the $`j`$th power as a sum of terms in $q^{j-u}J^{qu}$, $0\le u\le j$, gives

~~~math
 C(\theta^q)^j\in q^{(j-b)_+}\mathcal O .
~~~

Indeed $j-u+(qu-s+1)_+\ge j-b$, using $qu-s+1\ge u-b$ when $u>b$. Subtract the resulting upper bound on the image log size from $ga\ln q$ and use (4). This proves (3).

## What a second reading determines

Let $D$ be any monic integral polynomial with $D(\theta)\in J^s$. Write $U,V$ for the remainders of the **same** fair binary word of length $n$ modulo $A,D$ respectively. Using natural logarithms for mutual information, we have

~~~math
 \boxed{\displaystyle
 \mathop{\mathrm I}(U;V)\ge ds^2\ln q-g\,\delta(q^{2s-1},r).}           \tag{6}
~~~

For every integer $a\ge1$ we also have

~~~math
 \mathop{\mathrm I}(U;V)\ge
      d\ln q\sum_{k=1}^s\min(a,k)-g\,\delta(q^a,r).                    \tag{7}
~~~

Two choices of $D$ of interest are

~~~math
       D_{\rm pow}=\prod_i P_i^{[q]},\qquad
       D_{\rm rot}=\prod_i\frac{P_i^{[q]}(X^q)}{P_i(X)} .
~~~

In either case every factor belongs to $J$ upon evaluation at $\theta$. The first reads the unrotated $`q`$th powers. The second reads all the nonidentity rotations of the original roots by $`q`$th roots of unity, assuming these roots are all distinct.

For (6) use the common additive quotient

~~~math
       G=\mathcal O/(J^{2s-1}+D(\theta)\mathcal O).
~~~

The image of $D(\theta)\mathcal O$ modulo $J^{2s-1}$ is generated by $D(\theta)H_k\theta^t\in J^{s+k}$, of order dividing $q^{s-1-k}$. By (5),

~~~math
       \ln |G|\ge d\ln q\sum_{k=0}^{s-1}((2s-1-k)-(s-1-k))
                 =ds^2\ln q .
~~~

The common quotient value is a deterministic function of either remainder, so its entropy is at most their mutual information. Its entropy is at least the lower bound (4). This proves (6). Replacing $J^{2s-1}$ by $q^a\mathcal O$ gives (7), since $J^{s+k}\subseteq q^{k+1}\mathcal O$.

### Ordinary support bounds in a fiber

For $w$ positions write $S_A(w)$ for the log number of remainders modulo $A$ on a chosen digit alphabet containing $0,1$. Write $K_{A,D}(w)$ for the log of the largest number of distinct such remainders with a **single prescribed** remainder modulo $D$, maximizing over prescriptions. For any suffix length $L\ge g$,

~~~math
 \begin{aligned}
 S_A(w)-K_{A,D}(w)
   &\ge ds^2\ln q-g\,\delta(q^{2s-1},\lfloor L/g\rfloor)
   \\ &\hspace{12mm}-(S_A(w+L)-S_A(w)).
 \end{aligned} \tag{8}
~~~

Indeed the remainders in each fiber project to one point in $G$. Add one binary suffix supported on positions $w,\ldots,w+L-1$ per distinct projected suffix value in $G$. These translates are disjoint and the log number of them is bounded below by (4). The same argument gives the version with (7). In particular the log number of joint outputs is at most $S_D(w)+K_{A,D}(w)$. Formula (8) keeps the increment of the ordinary support explicit.

### A higher congruence for unrotated powers

Suppose the $P_i$ coincide modulo $q^b$ for some $b\ge1$ and $D(\theta)\in(q^b,P_1(\theta))^s$. Then the same proof gives

~~~math
       \mathop{\mathrm I}(U;V)\ge
                bds^2\ln q-g\,\delta(q^{b(2s-1)},r).                  \tag{9}
~~~

Indeed replace $q$ by $q^b$ throughout (5) and in the common quotient proof of (6). This also gives the corresponding replacement in (8). No Frobenius claim modulo $q^b$ for arbitrary input polynomials is needed.

For any monic integral $P$, write $P^{[k]}$ for the monic polynomial on the $`k`$th powers of its roots counted with multiplicity. Then

~~~math
             P^{[q^i]}\equiv P^{[q^{i+1}]}\pmod{q^{i+1}}
                                      \qquad(i\ge0).
~~~

In fact its coefficients up to sign are traces of powers of exterior powers of the integral companion matrix of $P$. For any integral matrix $M$, expand $\mathrm{tr}(M^{q^i})$ over cyclic strings of indices. An orbit of least period $q^j$ contributes $q^j z^{q^{i-j}}$, with $z$ the integral product on one period. The corresponding orbit at length $q^{i+1}$ contributes $q^j z^{q^{i+1-j}}$. Their difference is divisible by $q^{i+1}$ by Fermat's congruence followed by repeated application of the binomial theorem. The new orbits already have size $q^{i+1}$. This proves the congruence.

Thus on any list of powers $q^i$ starting at $i\ge b-1$, both the original and next polynomials coincide modulo $q^b$. Formula (9) applies to $D_{\rm pow}$.

## Consequences at the original prime

Use the [near-minima and the lift preserving degree](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) under failure of uniform growth. For $n=2^j$ let $y$ be the lifted multiplier modulo $p$ and $\beta$ the corresponding nontorsion unit of degree $d$. Write $P_i$ now for the minimal polynomial of $\beta^i$. Take $\rho$ and $Q$ at the exact minimum, with $T=\ln(1/\rho)$. We use

~~~math
 \ln M(\beta)\sim\rho,\qquad d\ll Q\rho^{1/3}/T,\qquad
 Q\ll n\rho/j,\qquad m=\lfloor\rho^{-1/5}\rfloor .
~~~

All powers through $m$ preserve degree. The $P_i$ for $1\le i\le m$ are distinct since the maximum modulus of the conjugates strictly increases. Every binary or signed comparison of words of length at most $2n$ at a single $y^i$ lifts, including comparisons of residue differences. Indeed the log of a nonzero norm at $\beta^i$ is at most $d\ln(8n)+2nm\ln M(\beta)=o(n)$, less than $\ln p$. Thus for $I\subseteq[1,m]$, $A=\prod_{i\in I}P_i$, the ordinary log count $S_A(n)$ is precisely $V_n(I)$ at $y$ in the [residue test](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#simultaneous-lists-of-strides). Likewise $D_q(A,n)=V_n(I)-V_{\lceil n/q\rceil}(qI)$ by lifting the word supported on multiples of $q$.

For each prime $q\le m$, let $h_q=\lfloor\ln m/\ln q\rfloor$ and take $`I_q=\{1,q,\ldots,q^{h_q}\}`$. All its polynomials coincide modulo $q$ by Frobenius. With $s=h_q+1$ we have $q^{4s-4}\le m^4$ and $n/(sd)\gg jT\rho^{-4/3}/s$. Thus the error per reading in (2) is $o(d)$ uniformly. In particular for every $2\le M\le m$,

~~~math
 \boxed{\begin{aligned}
 \sum_{\substack{q\le M\\q\ {\rm prime}}}
      \max_{\varnothing\ne I\subseteq[1,m]}
      \frac{V_n(I)-V_{\lceil n/q\rceil}(qI)}{|I|}
    &\ge \frac d2\sum_{\substack{q\le M\\q\ {\rm prime}}}
                                     h_q\ln q-o(d\,\pi(M))
    \\ &\ge (1/4-o(1))d\,\pi(M)\ln m .
 \end{aligned}}                                                      \tag{10}
~~~

Here $\pi(M)$ counts primes through $M$ and $h_q\ln q\ge(\ln m)/2$. Formula (1) applies also outside this interval with any fixed list satisfying the width requirement. The upper bound for summed losses in the ordinary rank test uses primes **above** its list cutoff. The lists producing (10) include $q$ itself, so those two estimates do not give a contradiction.

For common information take instead

~~~math
    s=\lfloor(h_q+1)/2\rfloor,\qquad
    I=\{q^{2i}:0\le i\lt s\},\qquad A=\prod_{i\in I}P_i .
~~~

Here $I$ and $qI$ are disjoint subsets of $[1,m]$. Use as the first reading the tuple at $y^i$ for $i\in I$. The second reading can be either the tuple at $y^i$ for $i\in qI$ or the array of all differences between a residue sum and residue zero at the first list. These implement $D_{\rm pow}$ and $D_{\rm rot}$ respectively. For the latter assertion, equality of those arrays lifts to equality of the differences over the number field. Fourier inversion on the residue classes says exactly that the difference word vanishes at every nonidentity rotation. The rotated roots are distinct since the powers at $qI$ have full degree and distinct minimal polynomials. This is also the [balance test](the-same-signed-word-balanced-at-every-small-modulus.md#the-exact-constraints-at-the-roots-of-unity). Thus the equivalence classes of words for each output are identical to those for its remainder. By (6) either pair of readings has mutual information at least $ds^2\ln q-o(sd)$ on the original $n$ bits.

There is also a large common reading at **one coordinate**. Use (9) with $s=1$, $b=h_q$ at the last pair of exponents $q^{h_q-1},q^{h_q}$. The two unrotated outputs of the same binary word have mutual information at least

~~~math
                 d h_q\ln q-o(d)\ge \tfrac d2\ln m-o(d).
~~~

This follows uniformly for every $q\le m$ since $q^{2h_q}\le m^2$.

For a statement about ordinary counts, returning to the disjoint lists above, simultaneously for every prime $q\le m$, both second readings and both the binary and signed alphabets, we have

~~~math
            S_A(w)-K_{A,D}(w)\ge ds^2\ln q-o(sd)                     \tag{11}
~~~

at all but $o(n)$ integer widths $n/2\le w\le n$. In particular a signed word balanced modulo $q$ gives the zero prescription for the rotation reading. To verify (11), take $`L=\lceil sd\,q^{4s-2}T\rceil`$ in (8). Then $q^{2s-1}\le m$, so $L=o(n)$ and the error from (4) is $o(sd)$. For either alphabet, $S_A(2n)\ll s m n\rho$. Indeed insert zeros for each stride, split the resulting word into at most $2m$ blocks of length $n$, use the [binary count at the near-minimum](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) and express signed words as differences of two binary words. By telescoping, the average of $(S_A(w+L)-S_A(w))/(sd)$ over the stated widths is $O(Ts m^3\rho)$. Even summed over all primes and alphabets this is $O(T^2m^4\rho)=o(1)$. Markov's inequality proves the simultaneous conclusion. The same conclusion with lower bound $d h_q\ln q-o(d)$ holds for the last pair of single readings, by the same suffix choice with $L=\lceil d q^{2h_q}T\rceil$ and (9). The entropy bounds at width $n$ need no exceptional widths.
