# A second moment for one common signing at every number of equations

Take $F=[0,n)$ and $g_i=x^i$ at any odd prime with $x\ne0$. There is no order hypothesis here. For a set $I$ of positions use the [lattice cost at threshold](random-binary-masks-recover-the-lattice-cost-for-every-list.md) $s$,

~~~math
 \Lambda_I=\left\{z\in\mathbb Z^I:\sum_{i\in I}z_i g_i=0\right\},
 \qquad B_s(I)=\min_{M\subseteq\Lambda_I}
       \left(\ln\det M+s(|I|-\mathop{\mathrm{rank}}M)\right).
~~~

The minimum runs over all sublattices with covolume taken in their spans, including the zero lattice of determinant one. Put

~~~math
             B=B_{\ln\sqrt2}(F),\qquad b=B/n,\qquad L=\ln(1/b).
~~~

Suppose $b\to0$. Let $K$ be a uniform subset of $F$ of prescribed size $k$ and put $q=k/n$. Assume $\ln(1/q)=o(L)$, which includes any fixed positive fraction and the whole list.

For an $h$ by $n$ matrix $A$ of independent fair bits count signings by

~~~math
     N_h(K)=\#\left\{\sigma\in\{-1,1\}^K:
             \sum_{i\in K} A_{ji}\sigma_i g_i=0\quad(1\le j\le h)\right\},
        \qquad R_h(K)=\Pr_A(N_h(K)>0).
~~~

Every site of $K$ must receive a sign. The probability is over the matrix for a given support. Put

~~~math
 \delta=\frac{\ln L+\ln(1/q)}{L},\qquad
 s_h=\min\{2b,q(\ln2)/h\},\qquad D_h=h(B-B_{s_h}(F)).
~~~

**Theorem.** Except on a fraction $\exp(-\Omega(k/L^2))$ of the $k$-sets, simultaneously for **all integers** $h\ge1$,

~~~math
 \boxed{\begin{aligned}
  \ln\mathbb E_A N_h(K)&=k\ln2-hB+O(\delta hB),
  \\ -\ln R_h(K)&=D_h+O(\delta hB),
  \\ \ln\frac{\mathbb E_A[N_h(K)^2]}{(\mathbb E_A N_h(K))^2}
                        &=D_h+O(\delta hB).
 \end{aligned}}                                                        \tag{1}
~~~

For $K=F$ there is no exceptional set. The second moment gives the correct cost on the scale $hB$ throughout. In particular, when $2hB\le k\ln2$, (4) below gives

~~~math
          0\le-\ln R_h(K)\le
          \ln\frac{\mathbb E_A[N_h(K)^2]}{(\mathbb E_A N_h(K))^2}
                                  \ll \delta hB .
~~~

This includes one equation and the regime $hB=o(n)$, where an additive error $o(n)$ need not suffice. Compare the [entropy formula for a growing number of equations](the-cost-of-a-common-signing-at-every-prime.md#the-prime-cycle-without-selecting-a-special-input).

A **fixed** signing has probability at most $\exp(-(1-O(\delta))hB)$ of succeeding on such a $K$. Thus making the signs depend on the masks changes the cost even on much smaller scales than the original width. The argument will also bound how close to uniform the agreements of two successful signings have to be for the second moment to be large.

## The exact split

For independent fair bits on a set $I$ write $p_I$ for their reading law and put

~~~math
       C_h(I)=\sum_y p_I(y)^{h+1},\qquad
            P(I)=-\ln\max_y p_I(y).
~~~

Take $U\subseteq K$ by independent retention with probability $1/2$ and put $V=K\setminus U$. Then

~~~math
    2^{-k}\mathbb E_A N_h(K)= C_h(K),\qquad
    4^{-k}\mathbb E_A[N_h(K)^2]=\mathbb E_U C_h(U)C_h(V).            \tag{2}
~~~

Indeed for a fixed signing the chance of success on one row is the binary mass at the reading of its negative sites, by complementing the row bits there. Average its $`h`$th power over uniform signs to get the first identity. For two independent uniform signings let $U$ be where they agree. The two equations on each row are equivalent to vanishing separately on $U$ and $V$, by adding and subtracting and using injectivity of doubling. Given $U$, the signs of the first word and the mask bits on the two parts are independent, proving the second identity.

The [full-list entropy estimate (2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) and monotonicity of Shannon entropy on adjoining independent digits imply for every $I$

~~~math
             e^{-hB-O(hB\delta)}\le C_h(I)\le e^{-hP(I)} .            \tag{3}
~~~

Here the first inequality also uses monotonicity of Rényi entropy in the order. We must upper bound the right side of (2) without losing a factor exponential in $n$ when $hB$ is small.

## Sets of positions that can contain a small peak cost

The following construction is a version of the [covering argument for small subset sums](../2026-12-19/counting-and-covering-masks-with-small-subset-sums.md#constructing-the-set). Here we use the full lattice cost $B$ and do not pass to an algebraic unit. Set $s=2b$. First,

~~~math
                          B_s(F)\ge B-O(B/L).                        \tag{4}
~~~

Always select a minimizer of greatest rank. Take $s'=2b(1+4/n)$. On the first $\lfloor n/2\rfloor$ sites the minimizer at $s'$ is nonzero because the cost of the zero lattice exceeds $B$, while deletion of sites and lowering the threshold cannot raise the minimum. Here $n$ tends to infinity since $B\ge\ln\sqrt2$ for a list of nonzero entries. Both end coordinates are active, meaning the lattice has a vector nonzero there. Otherwise one can shift the whole lattice one position towards the inactive end. The shifted relations still vanish since $x\ne0$. By the [isometric inclusion property](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) the shifted lattice lies in the same minimizer, contradicting extremality of the least or greatest active position. Translating into the full list makes every position active at $s'$. The active coordinate estimate (4) in the same reference now bounds the full codimension there by $O(B/L)$. Testing this lattice at $\ln\sqrt2$ gives $B_{s'}(F)\ge B-O(B/L)$. Decreasing the threshold to $s$ costs at most $n(s'-s)=O(b)$, proving (4).

Write $\theta_i$ for the phases in radians at $g_i$ under a uniform character, $V_i=1-\cos\theta_i$ and
$f_t(I)=-\ln\mathbb E\exp(-t\sum_{i\in I} V_i)$. We will use

~~~math
         t=q L^{-6},\qquad
         f_t(I)\ge (1-O(\delta)) B_s(I)
                              \quad\text{uniformly for all }I.         \tag{5}
~~~

To check the dependence on $q$, the [single-coordinate deletion argument and coloring proof](random-binary-masks-recover-the-lattice-cost-for-every-list.md#passing-to-small-parameters) applies with its auxiliary integer $h'=\lfloor1/b\rfloor$, so $s\le(h')^{-1/2}$. With $v_0=(h')^{-1/4}$ and $m$ the last index satisfying $v_0 4^{-m}\ge(h')^{-1/2}$, it gives

~~~math
       \mathbb E B_{v_0}(I_z)\ge
        e^{-Cz/\ln h'} B_s(I)\Pr(\mathop{\mathrm{Pois}}(2z)\lt m)
~~~

for independent retention at probability $e^{-z}$. Color with $a=\lceil L^7/q\rceil$ colors. Hölder and the [large parameter estimate (4)](random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters) give $f_t(I)\ge\mathbb E f_{at}(I_{\ln a})\ge(1-O(e^{-c L}))\mathbb E B_{v_0}(I_{\ln a})$. Since $at\ge L$, $\ln a=O(\delta L)$ and $m\gg L$, Markov on the Poisson variable proves (5).

For every $I\subseteq F$ there is a containing set $T=T(I)$ from a common family of at most $\exp(O(k/L^3))$ possibilities such that

~~~math
    P(I)\ge B_s(T)-O(\delta B)
             \ge B-2b\,|F\setminus T|-O(\delta B).                   \tag{6}
~~~

To prove it, start with $D=\varnothing$. Use the character law with density proportional to $\exp(-\sum_{i\in D} V_i/4)$. While some $i\in I\setminus D$ has mean $V_i$ above $\tau=b L^4/q$, adjoin the least such $i$ to $D$. Each step increases $f_{1/4}(D)$ by at least a constant times $\tau$, since $1-e^{-v/4}\gg v$ on $[0,2]$. Fourier inversion and $|\cos(\theta/2)|\le e^{-(1-\cos\theta)/4}$ give

~~~math
           f_{1/4}(D)\le f_{1/4}(I)\le P(I)\le B+O(\delta B),
~~~

the last inequality by the full Shannon bound. Hence $|D|=O(k/L^4)$ and the number of possible records $D$ is $\exp(O(k(\ln L+\ln(1/q))/L^4))$ by the binomial estimate. From the final record take $T$ to consist of $D$ and **all** sites with mean $V_i$ at most $\tau$. Clearly $I\subseteq T$.

For the final tilted law $\nu$, nonnegativity of relative entropy against the tilt at parameter $t$ on $T$ gives

~~~math
   f_{1/4}(D)-\tfrac14\sum_{i\in D}\mathbb E_\nu V_i
                \ge f_t(T)-t\sum_{i\in T}\mathbb E_\nu V_i .
~~~

As $t<1/4$, this implies $P(I)\ge f_t(T)-nt\tau$. Now $nt\tau=B/L^2$, $B_s(T)\le ns=2B$, and padding by zeros gives $B_s(T)\ge B_s(F)-s|F\setminus T|$. Equations (4) and (5) prove (6).

## Balancing the two complementary pieces

Use a family consisting of all possible containing sets $T$, all their pairwise unions, and all active sets of the greatest-rank minimizers on $F$ at all positive thresholds. The active sets are nested by the isometric inclusion property, so there are at most $n+1$ distinct ones. Except on a fraction $e^{-\Omega(k/L^2)}$ of the $k$-sets we have, simultaneously for the complement $D'$ of every member of the family,

~~~math
                    \big||K\cap D'|-q |D'|\big|\le k/L.                \tag{7}
~~~

Indeed sample independently at density $q$ and condition on size $k$, at a cost of at most $n+1$ in probability. The binomial tail bound gives failure probability $e^{-\Omega(k/L^2)}$ per set before conditioning, since the mean is at most $k$. The number of records is $\exp(O(k/L^3))$ and $\ln n=o(k/L^2)$ since $L\le\ln(n/\ln\sqrt2)$ and $\ln(1/q)=o(L)$. For $K=F$ the bound is deterministic. In particular $T(K)$ misses at most $n/L$ sites, so (6) bounds $P(K)$ below by $B-O(\delta B)$. This proves the fixed-signing estimate and the first line of (1).

Fix such a $K$. For a split let $d$ be the sum of the cardinalities of the complements of $T(U)$ and $T(V)$. For any specified two containing sets $T_1,T_2$ with corresponding complement size sum $d_0$, the probability of $U\subseteq T_1$, $V\subseteq T_2$ is zero if their union misses any position of $K$. Otherwise it is

~~~math
        2^{-|K\setminus T_1|-|K\setminus T_2|}
                          \le\exp\big(-(q\ln2)d_0+O(k/L)\big).
~~~

Sum over all pairs of records to get $\mathbb E_U e^{(q\ln2)d}\le e^{O(k/L)}$. Since $h s_h\le q\ln2$, Hölder with the constant function gives

~~~math
         \ln\mathbb E_U e^{h s_h d}
                   \le\frac{h s_h}{q\ln2}O(k/L)=O(hB/L).
~~~

Keeping the factor $h s_h/(q\ln2)$ is essential at small $h$.

## The lattice cost of the union and intersection

The set function $B_s$ is submodular. To see this, take minimizing lattices $M_1,M_2$ on $T_1,T_2$ padded by zeros. They are primitive in their respective kernels, since saturation inside the kernel would decrease the covolume at unchanged rank. In particular

~~~math
       M_2\cap\mathop{\mathrm{span}}M_1=M_2\cap M_1 .
~~~

Indeed an element of the left side is a relation supported on $T_1$. The equality also makes $M_1$ primitive in the sum. Projecting $M_2$ off $\mathop{\mathrm{span}}M_1$ thus contracts the orthogonal quotient of $M_2$ by $M_1\cap M_2$. By multiplying covolumes in orthogonal quotients,

~~~math
       \det(M_1+M_2)\det(M_1\cap M_2)\le \det M_1\det M_2 .
~~~

The ranks on the two sides have equal sums. Testing the sum on the union and the intersection lattice on the intersection proves

~~~math
       B_s(T_1)+B_s(T_2)\ge B_s(T_1\cup T_2)+B_s(T_1\cap T_2).
~~~

Now put $T_1=T(U)$ and $T_2=T(V)$. Their union contains $K$ and hence misses at most $n/L$ sites by (7). Its cost at $s=2b$ is at least $B-O(B/L)$ by padding and (4). The intersection misses at most $d$ sites. Lowering the threshold there to $s_h$ and padding gives a lower bound $B_{s_h}(F)-s_h d$. Thus (6) implies

~~~math
    P(U)+P(V)\ge B+B_{s_h}(F)-s_h d-O(\delta B).
~~~

Consequently the exponential moment of $d$ after (7) gives, for every $h\ge1$,

~~~math
     \mathbb E_U e^{-h(P(U)+P(V))}
             \le \exp\big(-2hB+D_h+O(\delta hB)\big).
~~~

Combining with (2), (3) and Cauchy–Schwarz proves

~~~math
       0\le-\ln R_h(K)\le
          \ln\frac{\mathbb E_A[N_h(K)^2]}{(\mathbb E_A N_h(K))^2}
                       \le D_h+O(\delta hB).
~~~

When $s_h=2b$ this proves (1) by (4).

## A matching bound for the probability

The reverse estimate on the cost holds even with arbitrary prescribed right sides. For $c$ in the product of $h$ prime cycles, let $R_h(K;c)$ be the probability that some signing has vector of readings $c$ in place of zero. We show

~~~math
                  R_h(K;c)\le\exp(-D_h+O(\delta hB)).
~~~

It suffices to treat $s_h<2b$, so $k\ln2<2hB$. We adapt the [count of possible differences](the-cost-of-a-common-signing-at-every-prime.md#counting-the-possible-differences-on-the-active-sites) with squared radius proportional to $hB$. Let $M$ minimize at $s_h$ on the full list, $W$ be its active set and $\kappa=|W|-\mathop{\mathrm{rank}}M$. As $s_h\le2b$, the [active coordinate estimate](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) gives

~~~math
      \kappa\ln\frac1{1-e^{-2s_h}}\le2\ln\det M\le2B,
                   \qquad \kappa=O(B/L).
~~~

Write $\pi$ for orthogonal projection off the span of $M$ in $\mathbb R^W$. For an integer vector $z$ on any set of sites write $Y(z)=\sum_i z_i g_i$. For fixed $a>0$, the possible vectors

~~~math
 \mathcal D(a)=\left\{\big(Y(z_0-z_j)\big)_{j=1}^h:
         z_j\in\mathbb Z^W\ (0\le j\le h),\quad
         \sum_{j=0}^h\|\pi z_j\|^2\le a hB\right\}
~~~

satisfy

~~~math
                \ln|\mathcal D(a)|\le h\ln\det M+O_a(\delta hB).
~~~

To verify this let $M_0$ be the saturation in $\mathbb Z^W$ and $D_0=\det M_0$. The lattice $\pi\mathbb Z^W$ has determinant $1/D_0$ by basis completion. Project $h+1$ copies orthogonally off the common diagonal by subtracting the row average. The resulting lattice has dimension $h\kappa$ and determinant $D_0^{-h}(h+1)^{-\kappa/2}$. Indeed subtract the zeroth row from every row before projecting, leaving the first row zero and $h$ arbitrary rows. On those rows the Gram matrix of the projection in each direction is $I_h-\mathbf1\mathbf1^{\mathsf T}/(h+1)$, of determinant $1/(h+1)$.

For $\kappa>0$ take a fundamental cell given by projecting $h$ copies of the centered Voronoi cell of $\pi\mathbb Z^W$ with zeroth row zero. Each original cell has uniform second moment at most $\kappa/12$. In fact projecting a uniform centered unit cube gives Haar measure modulo this lattice by surjectivity on tori, and taking the shortest representative decreases the norm. Projection off the diagonal also contracts, so at least half of the fundamental cell lies within radius $\sqrt{h\kappa}$. Translate that part by each lattice point within radius $\sqrt{a hB}$. Their interiors are disjoint inside a ball of radius $O_a(\sqrt{hB})$. The ball volume bound in dimension $h\kappa$ gives at most

~~~math
         2D_0^h(h+1)^{\kappa/2}
                    (C_a B/\kappa)^{h\kappa/2}
~~~

points. Each fixes all projected differences, allowing at most $[M_0:M]^h$ reading vectors. The extra log cost beyond $h\ln\det M$ is $O_a(\delta hB)$ since $\kappa\ll B/L$, $\ln(h+1)\le h$ and $\kappa>0$ implies $B\gg L$. When $\kappa=0$ the index alone suffices.

Take independent uniform sign rows $E_0,\ldots,E_h$ and generate $A_{ji}=(1-E_{0i}E_{ji})/2$. Conditional on $E_0$ the bits are independent and fair. Replacing each sign by its product with $E_{0i}$ converts the desired event into the existence of signs $\sigma$ on $K$ with

~~~math
      \left(\sum_{i\in K}(E_{0i}-E_{ji})\sigma_i g_i\right)_{j=1}^h=2c .
~~~

For fixed $\sigma$, take $z_j$ equal to $(E_{ji}\sigma_i)$ on $K\cap W$, padded by zeros on $W\setminus K$. For a standard Gaussian $G$ on the range of $\pi$,

~~~math
       \mathbb E e^{\|\pi z_j\|^2/4}
           =\mathbb E_{G,z_j} e^{\langle G,z_j\rangle/\sqrt2}
           \le\mathbb E_G e^{\|G\|^2/4}=2^{\kappa/2},
~~~

by the hyperbolic cosine bound. Multiplying over the rows, the probability that some signing exceeds total projected squared norm $a hB$ is at most

~~~math
          2^k 2^{(h+1)\kappa/2}e^{-a hB/4}\le e^{-3hB}
~~~

for a sufficiently large absolute $a$, because $k\ln2<2hB$. This error is negligible since $0\le D_h\le hB$.

Otherwise some choice of the outside signs on $K\setminus W$ must give a difference vector in $2c-\mathcal D(a)$ for the event to occur. Fix just these outside signs. Add fresh independent sign rows on $K\cap W$ to the outside rows. With probability at least half their total projected squared norm is at most $a hB$, independently of the outside event. In this case the combined differences lie in $2c+\mathcal D(4a)$ whenever the outside event holds, by subtracting an integer witness and using the triangle inequality.

Unconditionally the combined rows give independent full sign readings on $K$. Each has peak $e^{-P(K)}$ by translation and injectivity of doubling. Given the zeroth reading, any specified vector of differences thus has probability at most $e^{-hP(K)}$. The outside event for the fixed signs has probability at most $2|\mathcal D(4a)|e^{-hP(K)}$. Taking the union over the outside signs gives

~~~math
 \begin{aligned}
   R_h(K;c)
     &\le e^{-3hB}+2^{|K\setminus W|+1}|\mathcal D(4a)|e^{-hP(K)}
   \\ &\le \exp\big(-hB+q|F\setminus W|\ln2+h\ln\det M+O(\delta hB)\big)
   \\ &\le\exp\big(-D_h+O(\delta hB)\big).
 \end{aligned}
~~~

Here (7) costs $O(k/L)=O(hB/L)$ in the exponent, and $1=o(hB/L)$ in this range. The final inequality uses $h s_h=q\ln2$ and $|F\setminus W|\le n-\mathop{\mathrm{rank}}M$. Taking $c=0$ completes the proof of (1).

## The support of agreement between solutions

Give equal weight to all triples consisting of a matrix and an ordered pair of successful signings for that matrix. By (2) the agreement set $U$ has density $Z_h(U)$ proportional to $C_h(U)C_h(K\setminus U)$ relative to a fair split. Extend $s_t,D_t$ by their defining formulas to every real $t>0$. For every $r>0$ we have

~~~math
              \ln\mathbb E_U Z_h(U)^r
                   =D_{rh}-rD_h+O(\delta rhB).
~~~

Indeed the union and intersection bound applies to the exponential moment of $P(U)+P(V)$ at every real $t=rh>0$. By (3),

~~~math
    \ln\mathbb E_U (C_h(U)C_h(V))^r
                   \le -2tB+D_t+O(\delta tB).
~~~

For the reverse bound, (3) suffices when $s_t=2b$ by (4). Otherwise let $M$ minimize on $F$ at $s_t$, with active set $W$ and active codimension $\kappa=O(B/L)$ as before. Force $U\subseteq W$, an event of probability $2^{-|K\setminus W|}$. On this event the Shannon entropy of the binary sum on $U$ is at most that on $W$, which is at most $\ln\det M+O(\kappa)$ by the [entropy bound on the active sites](random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side). Hence $C_h(U)\ge\exp(-h(\ln\det M+O(\kappa)))$. Apply (3) to $V$ and (7) to $W$. Since $k\ln2<2tB$, $t s_t=q\ln2$ and $|F\setminus W|\le n-\mathop{\mathrm{rank}}M$, we get

~~~math
 \begin{aligned}
    \ln\mathbb E_U (C_h(U)C_h(V))^r
        &\ge -tB-t\ln\det M-q|F\setminus W|\ln2-O(\delta tB)
      \\&\ge -2tB+D_t-O(\delta tB).
 \end{aligned}
~~~

Normalizing by the moment at $r=1$ proves the formula. In particular, if $2hB\le (1-\epsilon)k\ln2$ with fixed $\epsilon>0$, choose a fixed $r>1$ with $2rhB\le k\ln2$. By (4) the log moment is $O(\delta rhB)$. The relative entropy against a fair split is at most this log moment divided by $r-1$, by Jensen under the weighted law. Thus every event of fair-split probability $\exp(-\Omega(hB))$ has vanishing weighted probability when $hB\to\infty$, by Hölder.

## Requiring all the words to lie in one fixed fiber

The same argument controls each large **individual** fiber. Use $\oplus$ for coordinatewise addition modulo two on $K$, and let $E$ be any fiber of the binary reading on $K$, of density $\mu=|E|/2^k$. Assume $-\ln\mu\le B+\Delta$ with $\Delta\ge0$. Let $A_j$ denote the $`j`$th random row restricted to $K$. For the same typical supports as in (1) and every $h\ge1$,

~~~math
   \boxed{\displaystyle
    -\ln\Pr_A\left(E\cap\bigcap_{j=1}^h(E\oplus A_j)\ne\varnothing\right)
                   =D_h+O\big(h(\Delta+\delta B)\big).}               \tag{8}
~~~

Indeed let $W_A$ be the density of that intersection and put
$w(U)=2^{-k}|E\cap(E\oplus U)|$, identifying each set of sites with its indicator word. For uniform $U$,

~~~math
      \mathbb E_A W_A=\mu^{h+1},\qquad
         \mathbb E_A W_A^2=\mathbb E_U w(U)^{h+1}.
~~~

For the second identity start with two independent uniform words and condition on their XOR $U$. The first word and its $h$ translates are independently uniform, and the corresponding second words differ from them by $U$.

If a word and its translate by $U$ have the same prescribed reading $y$, the contribution from sites of $U$ must be $\tfrac12\sum_{i\in U}g_i$ and that from the remaining sites must be $y-\tfrac12\sum_{i\in U}g_i$. Thus

~~~math
            w(U)\le e^{-P(U)-P(K\setminus U)}.
~~~

The estimate on $\mathbb E_U e^{-h(P(U)+P(V))}$ from the union and intersection argument, used with $h+1$, gives

~~~math
     \mathbb E_A W_A^2\le
               \exp\big(-2(h+1)B+D_{h+1}+O((h+1)\delta B)\big).
~~~

Cauchy–Schwarz bounds the negative log probability in (8) above by $D_{h+1}+O(h(\Delta+\delta B))$. Since $h s_h$ is nondecreasing and every integer sublattice has nonnegative log covolume, the objective for $hB_{s_h}(F)$ is nondecreasing in $h$ at every lattice. Therefore $(h+1)B_{s_{h+1}}(F)\ge hB_{s_h}(F)$, giving $D_{h+1}\le D_h+B$. For $h\ge L$ the extra $B$ is absorbed by the error. For $h\lt L$ one has $s_{h+1}=2b$ for large $L$ by $\ln(1/q)=o(L)$, so $D_{h+1}=O(hB/L)$ directly by (4).

One can even prescribe different fibers $E_0,\ldots,E_h$, each satisfying the same density bound. The density of $E_0\cap\bigcap_{j=1}^h(E_j\oplus A_j)$ has mean the product of the densities. Its second moment is the average over $U$ of the product of the $h+1$ functions $w_j(U)$ defined above for the respective fibers. Each obeys the same pointwise estimate, proving the same upper bound on the negative log probability.

For the other direction let $y_j$ be the respective readings. If a word $z$ belongs to the intersection then the signing $\sigma_i=1-2z_i$ has masked readings $y_j-y_0$ for all $j\ge1$, by subtracting the reading of $z$ from that of $z\oplus A_j$. The prescribed right side bound for $R_h(K;c)$ proves the lower bound on the negative log probability in (8) in both cases.

For any largest fiber $E$ one may take $\Delta=O(\delta B)$ by the Shannon bound. In particular for $h=1$,

~~~math
                2^k e^{-O(\delta B)}\le |E\oplus E|\le 2^k.
~~~

This bounds the logarithm of the reciprocal density by a vanishing fraction of the full entropy, complementing the [single-fiber XOR estimate](../2026-12-17/xor-doubling-and-bitwise-intersections-in-an-ordinary-prime-fiber.md).

## A criterion using just one equation and one support size

At the bit length $n=\lceil\log_2 p\rceil$ assume that $x$ has order at least $n$. Uniform exponential growth of the original binary sums is equivalent to the following finite comparison.

> For some fixed integer $d\ge2$, at every sufficiently large eligible input, at least half the sets $K$ of size $k=\lfloor n/d\rfloor$ have a largest binary fiber $E$ satisfying
>
> ~~~math
>                          |E\oplus E|^2\le 2^k |E|.                  \tag{9}
> ~~~

In fact one may replace $|E\oplus E|$ by $Z(K)$, the number of **sets** $U\subseteq K$ admitting a zero signing on every site of $U$, including the empty set. This counts each set just once. It is the size of the union of $E'\oplus E'$ over all binary fibers $E'$ on $K$. Since $R_1(K)=2^{-k} Z(K)$ and $e^{-P(K)}=2^{-k}|E|$, this stronger comparison gives $R_h(K)\le e^{-hP(K)/2}$ for every $h\ge1$ by independence of the rows.

If uniform growth fails, the [peak, support and lattice comparisons](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) supply a sequence with $b\to0$. For each fixed $d$, (8) gives $|E\oplus E|\ge2^k e^{-o(B)}$ on all but an $e^{-\Omega(k/L^2)}$ fraction of the sets $K$, for every largest fiber. But $|E|=2^k e^{-(1+o(1))B}$ there by (6) and (7) and the full entropy upper bound. Thus (9) fails.

Conversely if the full log binary support is at least $a n$ uniformly for some $a>0$, the [binary Sauer bound](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support) gives a dissociated set of size at least $c_a n$. The [translated dissociated set estimate (8)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) now yields

~~~math
       \mathbb E_K Z(K)\le
            \sum_{\substack{v\in\{-1,0,1\}^F\\\sum_i v_i g_i=0}}
                      q^{|\mathop{\mathrm{supp}}v|}
                             \le\exp(4nq^2/c_a).
~~~

Here inclusion of a prescribed $j$-set has probability at most $q^j$. Choose $d$ large enough that $4q/c_a<(\ln2)/4$. Markov gives $Z(K)\le 2^{k/2}$ with exponentially small failure probability, sufficient since $|E|\ge1$. This proves the equivalence.

The comparison has no unknown exponential rate in its statement. Proving it for one fixed $d$ remains open.
