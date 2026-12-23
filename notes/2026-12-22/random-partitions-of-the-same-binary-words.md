# Random partitions of the same binary words

The [row collision transition](high-moments-of-rows-at-the-binary-collision-transition.md#a-narrow-transition-for-one-sum-in-the-prime-cycle) can be confined to an interval **exponentially short in the row length**. This works both for a uniformly random partition into equal rows and for the original deterministic rows. The two arguments differ. For the original rows, a missing coefficient in a relation incurs an extra cost given by a finite Blaschke product. Summing this cost over the columns gives a count of transitions around cycles.

## Two partitions at one input

At an $n$-bit prime take $N=qL\le n$ and a nonzero multiplier $x$. Partition $[0,N)$ into $q$ rows of size $L$. For a set $A$ of rows let $c(A)$ be the probability that two independent uniform binary words on their union have equal sums of powers of $x$. Define

~~~math
   Z(t)=\sum_A c(A)t^{|A|},\qquad P(t)=q^{-1}\ln Z(t),\qquad
   b(t)=tP'(t),\qquad s=\ln(1+t)-\theta.
~~~

The parameter $\theta$ will be $LH$. The following identity uses the very same pairs of full words for every partition. Start with independent uniform words on all $N$ sites, conditioned on equality of their sums. Write $C$ for the unconditioned probability of that equality and $K$ for the number of rows on which the two words are identical. Then

~~~math
                  Z(t)=C t^q\,\mathbb E(1+2^L/t)^K .                 \tag{1}
~~~

In fact the probability of identity on a given set $J$ of rows together with equality of the sums is $`2^{-L|J|}c(J^c)`$. Expand the expectation by row subsets.

Assume the binary equality partition on $[0,N)$ agrees with the one at a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$. Fix a sufficiently large absolute constant $`B_0`$ and require

~~~math
  \tfrac12\le\theta=LH\le1,\qquad h=\lceil B_0/H\rceil,\qquad
  h\mid q,\qquad \mathbb Q(\alpha^h)=\mathbb Q(\alpha).
~~~

Write $\mathcal E=d\ln(6N)/q$. Take $L$ sufficiently large. All constants below are absolute with $`B_0`$ fixed. Put $`s_+=\max(s,0)`$.

**Theorem.** For the deterministic rows $`R_a=a+q[0,L)`$, uniformly for $1/4\le t\le4$,

~~~math
            \boxed{\displaystyle
              s_+-\mathcal E\le P(t)\le s_++C_0(d/q+e^{-cL}).}       \tag{2}
~~~

If instead the partition is uniformly random, its mean polynomial satisfies

~~~math
        s_+-\mathcal E\le q^{-1}\ln\mathbb E_{\rm part}Z(t)
                    \le s_++C_0(1/q+e^{-cL}).                       \tag{3}
~~~

With probability at least $1-\exp(-qe^{-cL})$ a single random partition satisfies the upper bound in (3) for **all** these $t$ after adding $e^{-cL}+\ln(q+1)/q$ to the right side. Indeed apply Markov's inequality to each coefficient with factor $(q+1)\exp(qe^{-cL})$.

The lower bound holds for every partition. There are at most $\exp(NH+d\ln(6N))$ distinct sums by the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). Padding and Cauchy–Schwarz give $c(A)\ge e^{-q\theta-q\mathcal E}$ for every $A$, and $Z(t)\ge1$.

## A determinant cost at the missing indices

Put $\beta=\alpha^h$, $B=\ln M(\beta)=hH$. The degree equality ensures this value of $B$ and $`B_0\le B\le B_0+1`$. Take the finite Blaschke product $\Phi$ with simple zeros at the reciprocals of all conjugates of $\beta$ outside the unit circle. Normalize the constant coefficient to be positive. Writing $`\Phi(z)=\sum_{l\ge0}\phi_l z^l`$ we have

~~~math
      \phi_0=e^{-B},\qquad \sum_{l\ge0}|\phi_l|^2=1,\qquad
                             \sum_{l\ge1}l|\phi_l|^2\le d.           \tag{4}
~~~

The second identity is Parseval. The last sum is the circle mean of $z\Phi'(z)\overline{\Phi(z)}$, which counts the zeros by the argument principle since $`|\Phi|=1`$ there.

For any finite $`T\subseteq\mathbb Z_{\ge0}`$ use the relation lattice

~~~math
     \Lambda_T=\{v\in\mathbb Z^T:\sum_{i\in T}v_i\beta^i=0\},\qquad
     b_i=\tfrac18\sum_{l\ge1:\ i-l\notin T}|\phi_l|^2
                       \quad(i\in T).
~~~

Negative indices are missing. For every rank-$`k`$ sublattice $`M\le\Lambda_T`$, there are $k$ distinct indices $i$ in $T$ forming a set $I$ such that

~~~math
                   \ln\det M\ge kB+\sum_{i\in I}b_i .               \tag{5}
~~~

The determinant denotes covolume in the span. Choose an integral basis with distinct highest nonzero indices, by taking a generator of the image at the last nonzero coordinate and recursing on the kernel. Order the basis by increasing highest index and perform Gram–Schmidt. At pivot $i$ the leading coefficient retains its original absolute value at least one. Every orthogonalized polynomial vanishes at all conjugates, since it is a real linear combination of integral relations.

Reverse its coefficients about $i$ to obtain $f(z)$. Then $f=\Phi w$ with $w$ analytic on the closed disk, and $`|w(0)|\ge e^B`$. Use the square norm of the Taylor coefficients. We have

~~~math
  \|f\|_2^2=\|w\|_2^2=|w(0)|^2+\|f-w(0)\Phi\|_2^2
           \ge |w(0)|^2\left(1+\sum_{l\ge1:\ i-l\notin T}|\phi_l|^2\right).
~~~

Indeed the indicated coefficients of $f$ vanish. The sum is at most one, so half the log of the last factor is at least $`b_i`$. Multiplying the orthogonalized lengths proves (5).

## Sorting the Gaussian scales and costs separately

We use the [stable lattice bound](high-moments-of-rows-at-the-binary-collision-transition.md#gaussian-sums-with-different-scales) and its function $\Psi$. Write $`\rho(D)=\sum_{v\in D}e^{-\pi\|v\|^2}`$. The increasing nonnegative convex function $\Psi$ satisfies

~~~math
    \Psi(y)=y_++O(\exp(-c' e^{2|y|})),\qquad
    \ln\rho(e^{-y}U)\le (\mathop{\mathrm{rank}}U)\Psi(y)
~~~

when $U$ is stable of determinant one, meaning all its sublattices have determinant at least one. In particular all slopes of $\Psi$ lie in $[0,1]$ by convexity and its behavior at infinity.

For arbitrary $`t_i>0`$ sort the $`t_i`$ in **decreasing** order as $`t_j^\downarrow`$ and the $`b_i`$ in **increasing** order as $`b_j^\uparrow`$, independently. Put $`m=|T|`$. Then

~~~math
 \boxed{\displaystyle
  \ln\rho\big(\mathop{\mathrm{diag}}(t_i^{-1})\Lambda_T\big)
       \le \sum_{j=1}^m
           \Psi\big(\ln t_j^\downarrow-B-b_j^\uparrow\big).}         \tag{6}
~~~

Indeed for every rank-$`k`$ sublattice of the scaled lattice, (5) bounds the log determinant of its preimage below by $`kB+\sum_{j\le k}b_j^\uparrow`$. Cauchy–Binet on a basis bounds the loss under scaling by $`\sum_{j\le k}\ln t_j^\downarrow`$, since each $k$-rowed coordinate minor is multiplied by at least $`\prod_{j\le k}(t_j^\downarrow)^{-1}`$. In particular the negative log determinant is at most the sum of the first $k$ terms of the decreasing list

~~~math
                      y_j=\ln t_j^\downarrow-B-b_j^\uparrow .
~~~

For clarity, split the scaled lattice successively by a positive-rank sublattice minimizing log determinant per rank, taking the orthogonal quotient at each step. Existence follows by discreteness of exterior powers. The minimizing sublattice is primitive, and each next minimum is at least the preceding one by lifting and multiplying determinants. Each piece after rescaling to determinant one is stable by minimality. Write $`x_1\ge\cdots\ge x_r`$ for the negatives of these minima, repeated with the ranks of the pieces. By summing Gaussian masses over cosets, using maximality at the centered coset by Poisson summation, the left side of (6) is at most $`\sum_{i\le r}\Psi(x_i)`$.

At each cumulative rank $k$ the pieces lift to a sublattice with negative log determinant $`\sum_{i\le k}x_i`$, hence $`\sum_{i\le k}x_i\le\sum_{j\le k}y_j`$. The left partial sums are linear between these ranks and the right partial sums concave, so the inequality holds at every $0\le k\le r$. Subtract $ka$ and maximize over $k$ to compare the sums of positive parts above any level $a$ on the two lists of length $r$. The linear comparison at $r$ and piecewise linear approximation of increasing convex functions give $`\sum_{i\le r}\Psi(x_i)\le\sum_{i\le r}\Psi(y_i)`$. The remaining terms are nonnegative. This proves (6), including rank zero.

## A moment bound with the entire missing-index cost

Take arbitrary positive integers $`j_i`$ on $T$, and let $`y_i'`$ be the phases in turns at $\beta^i$ of a Haar character on the generated additive group. By the [normalized Gaussian majorant](high-moments-of-rows-at-the-binary-collision-transition.md#two-ways-to-bound-a-binomial-digit),

~~~math
 \mathbb E\prod_{i\in T}\cos^{2j_i}(\pi y_i')
       \le \left(\prod_{i\in T}t_i^{-1}\right)
             \rho\big(\mathop{\mathrm{diag}}(t_i^{-1})\Lambda_T\big),
               \qquad t_i=\sqrt{\pi j_i}.
~~~

Indeed each cosine power is bounded by the characteristic function of masses proportional to $`e^{-k^2/j_i}`$, whose normalization is at least $`\sqrt{\pi j_i}`$. The comparison is pointwise with nonnegative functions by Poisson summation. Integration keeps precisely the relations. Only binary collisions need to lift from the prime, since this calculation is made at the unit.

Define $M(B',j)=(\pi j)^{-1/2}\exp\Psi(\ln\sqrt{\pi j}-B')$. By (6) we bound the expectation by the product of $`M(B+b_i',j_i)`$, where the $`b_i'`$ are the costs reordered so that the largest $`j_i`$ receive the smallest costs. For a small fixed $a>0$, and $j\ge ah$,

~~~math
            M(B+b,j)\le e^{-B-b}\exp(O(e^{-c_a L}))
                                 \qquad(0\le b\le1/8).
~~~

Indeed $`j e^{-2(B+b)}\gg_a L`$ with $`B_0`$ fixed. For **every** $j\ge1$ we also have $M(B+b,j)\le M(B,1)\le 3/5$ by the slope bound and by fixing $`B_0`$ sufficiently large. Consequently for $1\le j\le h$ put

~~~math
    m_j=\begin{cases}
           3/4,& j\lt ah,
           \\ e^{-B}\exp(C_a e^{-c_a L}),& j\ge ah .
         \end{cases}
~~~

Since $`(3/5)e^{1/8}<3/4`$, both estimates give $`M(B+b,j)\le e^{-b}m_j`$. The product therefore satisfies

~~~math
          \mathbb E\prod_{i\in T}\cos^{2j_i}(\pi y_i')
                \le e^{-\sum_{i\in T}b_i}\prod_{i\in T}m_{j_i}.     \tag{7}
~~~

In particular the full sum of the missing-index costs survives the independent sorting in (6).

## The original rows

For each row let $`u_a`$ be the product of the $L$ cosine squares evaluated on its powers of $\alpha$ at one Haar character. By binary lifting and Fourier inversion $`Z(t)=\mathbb E\prod_a(1+t u_a)`$. Partition the rows into the $h$ classes modulo $h$. Write $D=q/h$. Hölder bounds $Z(t)$ by the geometric mean of

~~~math
               \mathbb E\prod_{a\in G}(1+t u_a)^h
~~~

over these classes $G$. Each class uses consecutive powers of $\beta$ up to a common scalar, which preserves all relation tests. Within a class the rows are $i+D[0,L)$, $`0\le i<D`$, in the $\beta$ indices.

Expand the powers, and call $A\subseteq[0,D)$ the rows at positive orders $`j_i`$. Apply (7) on $T=A+D[0,L)$, repeating each order at all $L$ sites. The sum of the nonzero choices of order at one row after extracting the missing-index cost is bounded by

~~~math
      W=\sum_{j=1}^h\binom hj t^j m_j^L
                        \le \exp(hs_++O(e^{-cL})).                  \tag{8}
~~~

Indeed the terms with $j\ge ah$ contribute at most $`(1+t)^h e^{-BL}\exp(O(L e^{-c_a L}))`$, where $BL=h\theta$. The others cost at most $(3/4)^L\exp(h[\mathcal H(a)+a\ln4])$ with $\mathcal H$ the natural binary entropy and $`a<1/2`$. Choose $a$ sufficiently small once $`B_0`$ is fixed, using $h\ll L$.

For $l\ge1$ write $`e_l(A)`$ for the number of $i\in A$ whose predecessor $i-l\bmod D$ lies outside $A$. Every such index gives $L$ missing predecessors in $T$, including any that would have negative index. Thus

~~~math
             \sum_{i\in T} b_i
                      \ge \tfrac L8\sum_{l\ge1}|\phi_l|^2 e_l(A).
~~~

By (4) the weight $`w=\sum_{1\le l\le 4d}|\phi_l|^2`$ is at least $1-e^{-2B}-1/4\ge1/2$. Jensen with probabilities $`|\phi_l|^2/w`$ gives

~~~math
   \sum_{A\subseteq[0,D)}\exp\left(-\sum_{i\in T} b_i\right)
            \le\max_{1\le l\le4d}\ \sum_{A\subseteq[0,D)}
                              \exp\left(-\tfrac{L}{16}e_l(A)\right).
~~~

The shift by $l$ has $`g_l=\gcd(l,D)\le4d`$ cycles. Along each cycle the number of changes of membership is twice its contribution to $`e_l(A)`$. One starting bit per cycle and the set of edges with a change determine $A$. Ignoring the parity constraint on changes gives the bound

~~~math
                      2^{g_l}(1+e^{-L/32})^D .
~~~

This also holds for one-element cycles. Bound $`W^{|A|}`$ in (8) by $`\exp(Dhs_++O(De^{-cL}))`$. Summing with the last cycle estimate proves (2) after taking the geometric mean, since $Dh=q$.

## Uniformly random rows

For $0\le m\le N$ let $`\bar c_m`$ be the mean collision probability on a uniform $m$-set of positions. It decreases in $m$ by nested sampling and convolution. We show that for some $`c_1>0`$ and every fixed $\varepsilon>0$,

~~~math
 \begin{aligned}
            \bar c_m&\le2\exp(-c_1\min(m,q)),
            \\ \bar c_m&\le2\exp(-q\theta+qe^{-c_\varepsilon L})
                                              &&(m\ge\varepsilon N).
 \end{aligned}                                                       \tag{9}
~~~

Retain positions independently with probability $r=m/(2N)$. Their mean collision is at least $`\bar c_m/2`$ by Markov's inequality on the number retained. For an upper bound use Hölder on classes modulo $h$ as before, this time expanding $(1-r+r\cos^2(\pi y))^h$ at every site. The result is at most

~~~math
          \left(\mathbb E M(B,J)\right)^{N/h},
                \qquad J\sim\mathop{\mathrm{Bin}}(h,r),\quad M(B,0)=1.
~~~

Here one can discard the extra costs in (6). Since $M(B,j)\le3/5$ for all $j\ge1$, the expectation is at most $1-(2/5)(1-e^{-hr})\le\exp(-c\min(hr,1))$. This gives the first bound as $N/h\asymp q$. For $m\ge\varepsilon N$, the event $`J<\varepsilon h/4`$ has probability $`e^{-\Omega_\varepsilon(h)}`$ by the binomial tail bound. On its complement $`M(B,J)\le e^{-B}\exp(O(e^{-c_\varepsilon L}))`$. Since $B$ is bounded, this gives the second bound after decreasing $`c_\varepsilon`$.

For the random partition,

~~~math
          \mathbb E_{\rm part} Z(t)
                        =\sum_{k=0}^q \binom qk t^k\bar c_{kL}.
~~~

By (9) the terms with $kL\le q$ total at most $`2(1+4e^{-c_1 L})^q`$. Choose $\varepsilon$ small with $`\mathcal H(\varepsilon)+\varepsilon\ln4<c_1/2`$. The terms with $kL>q$ and $`k<\varepsilon q`$ total at most $`2e^{-c_1 q/2}`$. The remaining terms total at most $`2e^{qs+qe^{-c_\varepsilon L}}`$. This proves (3).

## An exponentially short interval in the original finite test

Suppose uniform exponential growth fails. Use the [long lifts with reduced units](high-moments-of-rows-at-the-binary-collision-transition.md#the-inputs-and-the-mean) with $L$ nearest to $(\ln2)/H$, rounding $q$ down from $n/L$ to a multiple of $h$ above. For each fixed unit one may raise the starting bit length until $\mathcal E\le e^{-L^2}$ and $hL/n\le1/L$ thereafter. At every sufficiently large bit length this gives inputs with $L\to\infty$, $qL\sim n$ and order greater than $p^{1/3}$. On these inputs

~~~math
                    P(t)=s_++O(e^{-cL})                              \tag{10}
~~~

simultaneously for the original partition and, with probability tending to one, a uniform random partition, on the whole interval of $t$. For the random assertion the extra $\ln(q+1)/q$ is absorbed by $\mathcal E$.

Define the center from **one ordinary collision of the full words** as in the [two-evaluation test (7)](high-moments-of-rows-at-the-binary-collision-transition.md#two-evaluations-determined-by-the-full-count),

~~~math
      v_* =\ln(C^{-1/q}-1),\qquad
      t_\pm=\exp(v_*\pm a_L).
~~~

Taking $t=4$ in (10) for the original rows and using $Z(t)\ge C(1+t)^q$ gives $-q^{-1}\ln C\ge\theta-O(e^{-cL})$. The reverse inequality to error $\mathcal E$ follows by counting the full support. Thus $`v_*=\ln(e^\theta-1)+O(e^{-cL})`$. By rounding $L$, we have $`|\theta-\ln2|\le H/2`$ and $`|v_*|\le(\ln2+o(1))/L`$.

Take $`a_L=e^{-c' L}`$ for an absolute $`0<c'<c`$, or use the explicit $`a_L=e^{-L/\ln L}`$ for $L>1$. At each of $`v_*\pm a_L`$, use both secants of length $`a_L/2`$ in $v=\ln t$. They stay on the indicated side of $\ln(e^\theta-1)$ and the error in their slopes from (10) is $o(1)$. Since $P(e^v)$ is convex with derivative $b(e^v)$,

~~~math
                  b(t_-)=o(1),\qquad b(t_+)=1/2+o(1).               \tag{11}
~~~

Condition on equality of the two sums after sampling the rows independently with probability $t/(1+t)$. Write $\mathcal V(v)$ for the conditional variance of the number of rows selected and $M$ for the Hamming distance of the two words on the selected rows. Integrating $`\mathcal V(v)=q\,d b(e^v)/dv`$ and using the [distance variance bound](translation-of-the-sums-after-erasing-rows.md#the-disagreement-patterns-before-discarding-the-words) yields

~~~math
 \begin{aligned}
       \max_{|v-v_*|\le a_L}\mathcal V(v)
                              &\ge (1/4-o(1))q/a_L,
       \\ \max_{|v-v_*|\le a_L}\mathop{\mathrm{Var}}_v(M)
                              &\ge (1/16-o(1))qL^2/a_L .
 \end{aligned}                                                       \tag{12}
~~~

The maximizing points can differ.

Consequently the original finite test remains equivalent to uniform growth with $`a_L=e^{-L/\ln L}`$. Explicitly, for all sufficiently large $L$, all $n$-bit primes, all multipliers of order greater than $p^{1/3}$ and all $n/2\le qL\le n$, require for the **original rows**

~~~math
          |v_*|\le 1/L\quad\Longrightarrow\quad
                          b(t_+)-b(t_-)\le1/4 .
~~~

Under uniform growth the premise is eventually impossible by the [dissociated subset argument](the-circle-of-zeros-of-the-row-collision-polynomial.md#why-growth-sends-the-zeros-away). Under failure (11) contradicts the conclusion. In particular even a uniform upper bound $q\exp(o(L))$ on the first variance in (12) throughout $`|v|\le2/L`$ would suffice for uniform growth. These arguments give lower bounds under failure and leave that upper bound open.
