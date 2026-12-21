# An exponential gain from two power bases at equal ranks

The first $k$ powers at a common nullity $k$ are independent in a rational lift. So is every consecutive block of $k$ powers. Repeating one basis $B$ times would give $(1+Bq)^k$ sums with digits from zero to $q$. There is a uniform exponential improvement for ordinary powers. The proof handles a common polynomial with arbitrary extra factors, including roots of unity.

## The prefix bound

Let $p$ be an odd prime, $x\in\mathbb F_p^\times$ and $S_v(x)$ the set of subset sums on $1,x,\ldots,x^{v-1}$. Write $qS_v$ for $q$ copies added together. Suppose $G$ is monic integral of degree $k\ge2$ with unit constant term and $G(x)=0\bmod p$. Assume $B\ge2$, $1\le q\le6$, the order of $x$ is at least $3k$, and

~~~math
   W(x)=0\bmod p,\qquad W\in\mathbb Z[T],\quad
   \deg W\lt Bk,\quad \max_i |W_i|\le q
             \quad\Longrightarrow\quad G\mid W .                       \tag{1}
~~~

**Theorem.** With $c=10^{-18}$ one has

~~~math
              \boxed{|qS_{Bk}(x)|\ge e^{ck}(1+Bq)^k.}                  \tag{2}
~~~

In the [equal rank experiment](a-partition-factor-and-linear-amplification-of-equal-ranks-in-prime-cycles.md#finite-counts-and-the-alternative), write $n=\lceil\log_2p\rceil$, $m=Ln$ with $L\ge68$. At every common nullity $k$, take $G$ equal to the monic gcd of the unpadded rows over $\mathbb Q$. The [padded matrix argument](reading-the-first-divergent-moment-by-comparing-two-ranks.md#from-equal-ranks-to-a-polynomial-at-the-prime) gives $\deg G=k$, $G(x)=0$ and $G$ divides a monic integral polynomial with unit constant term. It also gives a nontorsion unit factor, so $k\ge2$. The collision among binary words of width $n$ gives $k<n$. All $7^k$ digit sums on the first $k$ sites are distinct by (1), so $k\le\ln p/\ln7<n/2$. The order assumption follows. Consequently, simultaneously for every such input,

~~~math
 \boxed{\begin{aligned}
   \ln |S_n(x)|&\ge k\big(\ln(1+\lfloor n/k\rfloor)+c\big),
   \\ \ln p&\ge k\big(\ln(1+6\lfloor Ln/k\rfloor)+c\big).
 \end{aligned}}                                                         \tag{3}
~~~

In particular all nullities in the count at one prime obey the second restriction. In terms of $u=k/n$ this implies $u\ln(6L/u-5)+cu<\ln 2$. The estimate at the original binary prefix gives exponential growth at each linear nullity. It does not exclude a positive proportion of distinct linear nullities for fixed $L$.

## Independent sets and digit sums

Work in $V=\mathbb Q[T]/(G)$ with basis $e_i=T^i$, $0\le i<k$. Write $T$ also for multiplication by the variable, which is invertible. By (1) and $G(x)=0$, equality of digit sums of the stated length is identical in $V$ and at $x$. Monic division ensures integral quotients when needed.

For any rational vector list $v_1,\ldots,v_N$, let $I_j$ count independent $j$-subsets of its indices. The number of sums with digits zero through $q$ is at least

~~~math
                              \sum_j q^j I_j.                           \tag{4}
~~~

Indeed, on adjoining a nonzero last vector, each occupied line in its direction gains at least $q$ sums. Projecting the old list along that vector counts those lines. The lower bound follows by induction since independent sets containing the last vector correspond to independent sets of the projected list. A zero vector makes no change.

For $b$ lists each of rank at least $a$, (4) gives at least $(1+bq)^a$ sums on the combined list. Starting with an independent set of size $j\le a$, the next list contains $a-j$ vectors independent modulo it. Taking subsets of these vectors successively gives at least $\binom a j b^j$ independent $j$-sets for $j\le a$, by the binomial identity or by assigning each of $j$ selected places one of $b$ lists.

We first deal with the case in which $A=T^k$ is far in rank from a matrix with at most one nonzero entry per row and column. We then use the modular reading in the other case.

## From coordinate subspaces to one matrix

All matrices here act on $k$ coordinates over $\mathbb Q$. Allow a monomial matrix to have zero weights, so it has the form $P D$ with $P$ a permutation and $D$ diagonal. For an invertible matrix $A$ and a coordinate set $J$ put

~~~math
    r(J)=\min_{|I|=|J|}\mathop{\mathrm{rank}}A_{I^c,J},\qquad
    R=\mathbb E_J r(J)
~~~

where $J$ is a uniform subset. We claim

~~~math
                 \min_{P,D}\mathop{\mathrm{rank}}(A-PD)\le2240R .         \tag{5}
~~~

Let $E_I$ be the coordinate space on $I$, and $U_J$ the diagonal matrix with sign $-1$ exactly on $J$. Choose $I=I(J)$ attaining the minimum and set $C_J=A U_J A^{-1}$. On $AE_J$, the difference $C_J-U_I$ has rank $r(J)$. On $AE_{J^c}$ it has rank at most $r(J^c)+|I\cap I(J^c)|$. The intersection size is at most $r(J)+r(J^c)$, since the two images span the whole space and projecting them off $I\cup I(J^c)$ costs at most that much rank. Thus

~~~math
                      \mathbb E_J\mathop{\mathrm{rank}}(C_J-U_{I(J)})
                             \le4R .
~~~

The signs of $U_{I(J)}$ are functions $f_i(J)$ on the group of subsets with symmetric difference as addition. Since $C_{J+K}=C_J C_K$, the sum over $i$ of the probabilities that $f_i(J+K)\ne f_i(J)f_i(K)$ for independent uniform $J,K$ is at most $12R$, by the rank triangle inequality. Each sign function $f$ differs from some character on a fraction at most its failure probability. In fact

~~~math
  \mathbb E f(J)f(K)f(J+K)=\sum_\chi\widehat f(\chi)^3
      \le\max_\chi\widehat f(\chi)
~~~

by Parseval, with normalized Fourier coefficients. The two sides are one minus twice the failure probability and one minus twice the least disagreement probability, respectively.

Replace each sign by such a character, obtaining $H_J$ with entries $(-1)^{|J\cap D_i|}$. The mean rank distance from $C_J$ is at most $16R$. Both families now respect addition exactly. Writing any $J$ as the sum of uniform $K$ and $J+K$ gives, for $a=32R$,

~~~math
                    \mathop{\mathrm{rank}}(C_J-H_J)\le a
                             \quad\text{for every }J.                  \tag{6}
~~~

There are at most $a$ empty $D_i$, by using the full set for $J$. For any $V_0$ let $S$ consist of the rows with $D_i\cap V_0\ne\varnothing$. Take $J$ uniform among subsets of $V_0$. In $AU_J-H_J A$, restricted to columns outside $V_0$, every row in $S$ is twice its original row with probability $1/2$ and zero otherwise. Count the surviving members of an independent row set. By (6),

~~~math
                \mathop{\mathrm{rank}} A_{S,V_0^c}\le2a,\qquad
                                |S|\le |V_0|+2a .
~~~

Averaging the last inequality over uniform $V_0$ gives at most $10a$ sets $D_i$ of size at least two. Indeed each contributes at least $3/4$ to the mean of $|S|$, and each singleton contributes $1/2$. Taking $V_0$ equal to the set of labels of all singleton rows shows there are at most $2a$ repetitions after retaining one of each. We can change at most $13a$ rows to obtain a permutation of the coordinate characters. For the corresponding permutation matrix $P$, (6) implies

~~~math
          \mathop{\mathrm{rank}}(P^{-1}A U_J-U_J P^{-1}A)\le14a
                         \quad\text{for every }J .
~~~

Put $M=P^{-1}A$. Every submatrix of $M$ with disjoint row and column sets has rank at most $14a$. Take a largest invertible minor $M_{I,J}$ of this kind, of size $s$. If $s=0$ then $M$ is diagonal. Otherwise $`M_{*,J}M_{I,J}^{-1}M_{I,*}`$ agrees with $M$ off the diagonal outside the rows and columns indexed by $I\cup J$, by bordering the minor. Subtracting this rank-$`s`$ matrix and a diagonal leaves rank at most $4s$. This proves (5) since $5\cdot14\cdot32=2240$.

## The gain in the independent set counts

Use the two bases given by the identity and $A$. For each $2\le j\le k$ with $j\ge k/2$ their combined list satisfies

~~~math
                       I_j\ge\binom k j 2^j 2^{R/32}.                  \tag{7}
~~~

Choose the indices $J$ from the second basis first, $t=|J|\le j$. In the quotient by $AE_J$ take a basis of $k-t$ coordinate images. The remaining coordinate images have rank at least $r(J)$ there. In fact if $I$ consists of the $t$ remaining indices then this rank is $`t-\dim(E_I\cap AE_J)=\mathop{\mathrm{rank}}A_{I^c,J}`$. Fix $r(J)$ independent ones. Each choice of $h$ of them extends to a basis by $k-t-h$ members of the first coordinate basis in the quotient. This gives at least

~~~math
     \sum_h\binom{r(J)}h\binom{k-t-h}{j-t-h}
             \ \ge\ \binom{k-t}{j-t}\,2^{r(J)(j-t)/k}                 \tag{8}
~~~

ways to complete $J$ to size $j$. Indeed the sum divided by $\binom{k-t}{j-t}$ is the expectation of two to the intersection size of a uniform $(j-t)$-subset of $k-t$ places with $r(J)$ fixed places. Use Jensen, with the case $t=k$ read directly.

The weights $\binom{k-t}{j-t}$ on $J$ sum to $\binom k j 2^j$. Their normalized distribution is $J=U\cap W$ for $U$ a uniform subset and $W$ an independent uniform $j$-set. If $W'$ is an independent uniform $(j-1)$-set then

~~~math
              \mathbb E[(j-|J|)r(J)]
                    =\frac j2\mathbb E r(U\cap W') .
~~~

This follows by summing over a marked element of $W$ missing from $U$.

For any union $J=\bigcup_s J_s$ we have $r(J)\le2\sum_s r(J_s)$. Indeed take the union of optimal coordinate sets $I(J_s)$. Projection of $AE_J$ off their union has rank at most $\sum_s r(J_s)$. Conversely projection of that coordinate union space modulo $AE_J$ has rank at most the same sum, by the equal dimensions of each paired space. Thus any excess of the union size over $|J|$ is at most this sum. Trim or enlarge the coordinate set to size $|J|$.

As $j-1\ge k/4$, four $(j-1)$-sets can cover the coordinates. Apply a common uniform permutation to such a cover, independently of $U$, and intersect with $U$. The union bound for $r$ yields $R\le8\mathbb E r(U\cap W')$. Hence $\mathbb E[(j-|J|)r(J)]\ge kR/32$. Jensen in (8) proves (7).

## Averaging over consecutive pairs

For completeness we prove the needed concavity. For a rational vector list let $f$ be the polynomial summing $\prod_{i\in I}z_i$ over independent $j$-sets. When nonzero, $f^{1/j}$ is concave for nonnegative weights. Work first at positive weights, deleting zero vectors. For $j=1$ the assertion is immediate. For $j\ge2$ it suffices that the Hessian $H$ has only one positive eigenvalue. Indeed $Hz=(j-1)\nabla f$ and $z^t H z=j(j-1)f>0$, so the quadratic form is nonpositive on the $H$-orthogonal complement of $z$. Equivalently,

~~~math
                       H\preceq\frac{j-1}{jf}\nabla f\nabla f^t ,
~~~

which is the required second derivative condition. For $j=2$ the Hessian is the all-ones matrix minus the sum of the all-ones blocks on parallel classes.

For $j\ge3$, each derivative $f_i$ is the analogous polynomial at size $j-1$ after projecting along vector $i$ and deleting it. These derivatives are positive because each nonzero vector extends to an independent $j$-set. Apply the second derivative condition inductively to them. Using $(j-2)H=\sum_i z_i\nabla^2 f_i$ gives

~~~math
            H\preceq H D H,\qquad D_{ii}=\frac{z_i}{(j-1)f_i}
~~~

with $D$ diagonal. Thus $D^{1/2}HD^{1/2}$ is bounded above by its square, so every positive eigenvalue is at least one. It is nonnegative with connected graph, since every nonparallel pair extends to an independent $j$-set. It has positive eigenvector $D^{-1/2}z$ of eigenvalue one. Perron–Frobenius gives the desired assertion, and continuity extends concavity to the boundary. In particular $f$ is log concave wherever it is positive.

Apply this to the $B$ consecutive blocks of $k$ powers. Pair consecutive blocks, leaving the last alone if necessary. Take a weight vector supported on each pair with weight $B/2$ per site, or on the singleton block with weight $B$ per site. With probabilities $2/B$ per pair and $1/B$ for a singleton these average to all ones. Each pair is an invertible transform of the two bases in (7). By log concavity,

~~~math
           I_j\ge \binom k j B^j 2^{R/48}
                         \qquad(j\ge2,\ j\ge k/2),
~~~

since paired blocks have weight at least $2/3$. At all other sizes use $I_j\ge\binom k j B^j$. In (4) the fraction of the baseline $(1+Bq)^k$ at the improved sizes is at least $4/9$. This follows from the binomial distribution with success probability $Bq/(1+Bq)\ge2/3$, treating $k=2$ directly and using symmetry at probability $1/2$ for $k\ge3$. Jensen gives

~~~math
                       |qS_{Bk}(x)|\ge(1+Bq)^k 2^{R/108}.              \tag{9}
~~~

If $R\ge10^{-15}k$, this proves (2).

## When the two bases nearly agree

Suppose $R<10^{-15}k$. By (5) write $D e_i=c_i e_{\sigma(i)}$ with $\sigma$ a permutation, $c_i$ rational and

~~~math
              r=\mathop{\mathrm{rank}}(T^k-D)\le 10^{-11}k .
~~~

Put $\eta=10^{-5}$. We show that for some integer $s$ and sign $b$,

~~~math
      |s-k|\le20\eta k,\qquad
      H=\gcd(G,T^s-b),\qquad h=\deg H\ge(1-2\eta)k.                  \tag{10}
~~~

For every integer $l$ with $|l|<k$, the commutator of $D$ with $T^l$ has rank at most $2r$, since $T^k$ commutes with $T^l$. Restrict to columns $i$ with both $i+l$ and $\sigma(i)+l$ in the coordinate range. The columns are

~~~math
                  c_{i+l} e_{\sigma(i+l)}-c_i e_{\sigma(i)+l}.
~~~

Each row has at most two nonzero entries. A basis of the row space must cover every nonzero column, so there are at most $4r$ nonzero columns. Summing over $l$ gives at most $8kr$ failures of equality of the two terms. Call $i$ good if $c_i\ne0$ and it has at most $\eta k$ failures. At most $r+8r/\eta\le\eta k$ indices are not good.

For a good $i$ put $a=\sigma(i)-i$. On the interval of $k-|a|$ columns $j$ with $j+a$ in range, $D$ agrees with $c_iT^a$ except on at most $\eta k$ columns. Therefore the restriction of $T^k-c_iT^a$ to these consecutive columns has rank at most $r+\eta k\le2\eta k$. On any $v$ consecutive columns its rank is

~~~math
              \min\{v,\ k-\deg\gcd(G,T^{k-a}-c_i)\}.
~~~

Indeed the kernel consists of multiples of $G/\gcd(G,T^{k-a}-c_i)$, and an initial shift is invertible. In particular, when $a\ge0$, either $a\le2\eta k$ or $a\ge(1-2\eta)k$. There are at most $2\eta k$ indices with displacement in the latter range, since then $i+1\le2\eta k$. The total positive displacement is thus at most $5\eta k^2$, including the indices that are not good. As the displacements sum to zero, some good index has $|a|\le20\eta k$. The same rank formula at that index gives (10) for $s=k-a$ and $b=c_i$. This nonzero rational number is a power of a root of $G$ since $h>0$. It is a rational algebraic unit, hence a sign.

## Switching two digits at the prime

In the quotient by $H$, powers repeat every $s$ sites up to sign. At the original multiplier $x^s-b\ne0$, since $2s<3k$. We use this discrepancy on many positions simultaneously.

Take $u\le h$ sites in each of $l$ blocks with starts $0,s,\ldots,(l-1)s$, always the first $u$ sites. We require $(l-1)s+u\le Bk$. Since $h\le s$ the blocks used are disjoint. Multiply the digit set at block $j$ by $b^j$, which only translates the total set. The new readings in the prime field have the form

~~~math
           \sum_{i\lt u} x^i\sum_{j\lt l} z_{ij}(b x^s)^j,
                 \qquad 0\le z_{ij}\le q .
~~~

Read modulo $H$ in characteristic zero and the readings depend exactly on the $u$ sums $t_i=\sum_j z_{ij}$ since $1,\ldots,T^{u-1}$ are independent there. Distinct lists of these sums give distinct readings in the prime field by (1). The sign changes preserve the difference digit bound.

For $2\le B\le64$ take $l=B$, $u=\min(h,Bk-(B-1)s)$, so $u\ge0.987k$. At fixed $t_i=t$ we can allow

~~~math
                            1+\min(q,t,lq-t)
~~~

choices in the first two digits, all with the same sum. Indeed choose that sum as close to $q$ as possible in $[\max(0,t-(l-2)q),\min(2q,t)]$, fixing the other digits accordingly. Varying the first digit then contributes a common nonzero multiplier $1-bx^s$ times an interval of digits at each site $i$. All the resulting readings at fixed totals are distinct, by (1) on the first $u\le k$ sites. Summing independently over the totals gives

~~~math
              |qS_{Bk}(x)|\ge\big((q+1)(1+(B-1)q)\big)^u .
~~~

The base is at least $4(1+Bq)/3$ for $B\ge2$, $q\ge1$, and it is less than $e^8$ for $B\le64$, $q\le6$. Thus the gain in logarithm over the baseline is at least $(\ln(4/3)-0.013\cdot8)k$.

For $B>64$ take $l=\lfloor Bk/s\rfloor\ge0.98B$, $u=h$, and $a=\lfloor l/4\rfloor\ge0.2B$. Restrict each $t_i$ to $[aq,(l-a)q]$, giving at least $0.49Bq$ choices. In each of the first $a$ disjoint pairs of consecutive blocks, give the two digits at every site total $q$. The remaining blocks can supply the prescribed balance. The free digits contribute, up to translation and the common nonzero factor $1-bx^s$, all sums with digits through $q$ on the $a$ lists

~~~math
                       x^{2js+i},\qquad i\lt h,\quad 0\le j\lt a .
~~~

These sums lift by (1), and every list is independent in $V$. Hence their number is at least $(1+aq)^h$ by (4). Including the choices of totals gives

~~~math
            |qS_{Bk}(x)|\ge(0.09(Bq)^2)^h
                     \ge e^k(1+Bq)^k .
~~~

The last inequality follows from $h\ge0.99k$, by checking $0.99\ln(0.09 z^2)-\ln(1+z)>1$ at $z=64$ and using monotonicity thereafter. This finishes the proof of (2).

## Repeated switching at any signed period

Here is a stronger bound for the part of a nullity contributed by a divisor of $T^s-b$. It only requires the binary prefix. Suppose all signed relations of width $v$ at $x$ are divisible by $G$ over $\mathbb Q$, and $`\mathop{\mathrm{ord}}_p(x)\ge2v`$. For a sign $b$ and $1\le s\le v$ put

~~~math
          h=\deg\gcd(G,T^s-b),\qquad l=\lfloor v/s\rfloor,
              \qquad \varphi=(1+\sqrt5)/2 .
~~~

As $l\to\infty$ we have uniformly

~~~math
   \boxed{\displaystyle
       \ln |S_v(x)|\ge h\left(
        \frac{\ln^2 l}{2\ln\varphi}
                     -O(\ln l\,\ln\ln l)\right).}                     \tag{11}
~~~

At an equal rank input take $v=n$, where the order condition holds. Thus every signed period with $n/s\to\infty$ has $h\le(2\ln\varphi+o(1))\ln p/\ln^2(n/s)$. One can also use $v=\lfloor Ln/2\rfloor$. This estimate does not charge factors without finite order.

Let $a_1=1$, $a_2=2$ and $a_t=a_{t-1}+a_{t-2}$. Set $P_j(Y)=\prod_{t=1}^j(1-Y^{a_t})$, including $P_0=1$, and $d_j=1+\deg P_j$. For any nonnegative integers $m_0,\ldots,m_J$ we prove the finite estimate

~~~math
        \sum_{j=0}^J m_j d_j\le l
           \quad\Longrightarrow\quad
           |S_v(x)|\ge\prod_{j=0}^J(1+m_j)^h .                         \tag{12}
~~~

The reason for these steps is that **every consecutive subproduct** has coefficients in $`\{-1,0,1\}`$. To verify this start anywhere in the sequence, renumber the steps $c_1,c_2,\ldots$ and write $Q_t=\prod_{i=1}^t(1-Y^{c_i})$. The first two steps give the claim directly. For $t\ge3$ consider $Q_{t-1}-Y^{c_t}Q_{t-1}$. By induction only the overlap $c_t\le z\le c_{t+1}-c_2$ needs checking, since $\deg Q_j=c_{j+2}-c_2$. At such a $z$, the coefficient of $Y^z$ in $Q_t$ is

~~~math
       -[Y^{z-c_{t-1}}]\,(1+Y^{c_{t-2}})Q_{t-2}
       =-[Y^{z-c_{t-1}}]\,(1-Y^{2c_{t-2}})Q_{t-3}.
~~~

Indeed $z>\deg Q_{t-2}$ and $z-c_t<c_{t-1}$. The final two copies have disjoint supports since $\deg Q_{t-3}=c_{t-1}-c_2<2c_{t-2}$. This proves the coefficient claim.

Allocate disjoint intervals of $Y$-exponents in $[0,l)$ to $m_j$ copies of $P_j$, each interval of length $d_j$. A copy starting at $u$ is $Y^uP_j(Y)$. For every $0\le i<h$ and every $j$, choose an integer $w_{ij}$ between zero and $m_j$ and include the first $w_{ij}$ copies at that level, multiplied by $T^i$. Sum these polynomials after substituting $Y=bT^s$. These sums use a subset of a single prescribed signed list of width $v$. Indeed the copies are disjoint at each $i$, and $h\le s$. Its support at $x$ is a translate of a subset of $S_v(x)$, by complementing the fixed negative signs.

Suppose two choices read the same at $x$ and let $j$ be their first differing level. Divide the difference by $P_j(bT^s)$. This is legitimate at $x$ since for every factor used, $`2sa_t<2v\le\mathop{\mathrm{ord}}_p(x)`$ by $m_j\ge1$ and $d_j\le l$. The quotient is again a signed word of width at most $v$. The copies remain in their own intervals, and each quotient of products is a consecutive subproduct. Thus the quotient must be divisible by $G$. But modulo $\gcd(G,T^s-b)$ it reduces to

~~~math
                        \sum_{i\lt h}(w_{ij}-w'_{ij})T^i ,
~~~

since $Y=1$ and the later levels still contain a vanishing factor. This nonzero polynomial has degree less than $h$, a contradiction proving (12).

Finally take $J=\lfloor\ln l/\ln\varphi\rfloor$ and $m_j=\lfloor l/((J+1)d_j)\rfloor$. Since $d_j\le C\varphi^j$ by the recurrence, the logarithm of the product in (12) is at least

~~~math
        h\sum_{j=0}^J(\ln l-j\ln\varphi-\ln(C(J+1))) ,
~~~

which gives (11).
