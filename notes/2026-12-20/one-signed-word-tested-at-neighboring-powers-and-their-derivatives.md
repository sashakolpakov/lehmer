# One signed word tested at neighboring powers and their derivatives

The [single real conjugate estimate](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) extends to the same random word read at several positive real nodes. Each node can also require several derivatives to vanish. There is no lower bound on the separation of the nodes. This matters for comparing consecutive powers of a Salem number very close to one.

## The joint return estimate

Fix a dimension bound $D$ and a constant $C\ge1$. Use any multiset of $d\le D$ nodes

~~~math
              e^{g r_i},\qquad r_1=1,\qquad
           1\le r_i\le C,\qquad H=g\sum_{i=1}^d r_i ,
~~~

where $g\to0$. Let $w_0=1$ and $w_{-c}=w_c\ge0$ for positive integers $c$. Write $Z_m(w)$ for the sum of $\prod_{j<m} w_{c_j}$ over integer words for which $\sum_{j<m} c_j X^j$ vanishes at all the nodes with the specified multiplicities.

For $0<\epsilon<1/4$ and $w_c\le L g^c$ for all $c\ge1$ with $L$ fixed, one has uniformly in the nodes, weights and $m\ge1$,

~~~math
     \boxed{\displaystyle
      m^{-1}\ln Z_m(w)
          \le \big(\ln\sum_c w_c-H\big)_++O_{D,C,L,\epsilon}(g^{3-\epsilon}).
           }                                                         \tag{1}
~~~

The same bound holds when $w_c\le L(Lg)^c$. For **each fixed integer** $K\ge4$ the error improves to $O_{D,C,L,K}(g^K)$ provided the first node alone passes a finite test. There are fixed $R,B$ such that it suffices that

~~~math
       \left|\sum_{i=1}^j c_i e^{-g s_i}\right|>2g^B
   \quad\left(1\le j\lt R,\quad 1=s_1<\cdots\lt s_j\le g^{-2},
                      \quad 1\le |c_i|\le K\right)                   \tag{2}
~~~

for integer positions and digits. For arbitrarily small $\delta>0$ there is an open interval of such $g$ in $[\delta,2\delta]$. The other nodes can even be chosen after fixing this interval.

Two useful normalizations are the signed series $w_{\pm1}=z$, $w_c=0$ for $|c|>1$, and the exponential series with $w_c=I_c(t)/I_0(t)$, where $I_c(t)$ are the Fourier coefficients of $e^{t\cos y}$. For the former write $Z_m(z)$, and for the latter put $F_m(t)=I_0(t)^m Z_m(w)$. Under (2), uniformly,

~~~math
 \boxed{\begin{aligned}
      m^{-1}\ln Z_m(z) &\le (\ln(1+2z)-H)_+ + O(g^K)
                                               &&(0\le z\le1/2),
      \\ m^{-1}\ln F_m(t) &\le\max(\ln I_0(t),t-H)+O(g^K)
                                               &&(t\ge0).
 \end{aligned}}                                                      \tag{3}
~~~

Without (2) replace the error by that of (1). The estimates refine the [first-order bound in bounded dimension](../2026-12-19/the-critical-pressure-in-bounded-expanding-dimension.md#a-uniform-theorem-for-signed-words) for these positive nodes.

## Consequence for the same word at the same prime

Suppose there are Salem numbers tending to one. We can select Salem bases $\alpha$ and integers $q\to\infty$ with $g=q\ln\alpha\to0$. The following holds for every fixed $D,C,K$ on one selected sequence. Take **any** multiset $S$ of at most $D$ integers in $[q,Cq]$ containing $q$, and put

~~~math
                           H_S=(\ln\alpha)\sum_{a\in S}a .
~~~

Choose a sufficiently large reducing prime $p$ for each base, $x=\alpha\bmod p$, $m=\lfloor(\log_2 p)/2\rfloor$. Take two independent binary words of length $m$, with independent bits of bias $b\in[0,1]$, and form their difference polynomial $P$. Let $E_S$ require $P$ to vanish at the $x^a$ for $a\in S$ with the specified multiplicities. Define $u=-\ln(b^2+(1-b)^2)$. Uniformly over the multisets and the bias,

~~~math
       \boxed{\displaystyle
           -m^{-1}\ln\Pr(E_S)=\min(u,H_S)+O_{D,C,K}(g^K).
              }                                                       \tag{4}
~~~

In particular, adding one test at an exponent $a\in[q,Cq]$ has conditional cost

~~~math
  -m^{-1}\ln\Pr(E_{S\cup\{a\}}\mid E_S)
        =\min\big(a\ln\alpha,(u-H_S)_+\big)+O_{D,C,K}(g^K).            \tag{5}
~~~

Here the union adds a copy even at an exponent already present. Taking $a=q+1$ after $`S=\{q\}`$ tests a nearby power. Taking $a=q$ tests the derivative at $x^q$. At fair bias their costs per site are respectively $(q+1)\ln\alpha$ and $q\ln\alpha$ to every fixed order in $g$. In particular no polynomial-size excess over the predicted pressure can be forced merely by adjoining a fixed number of such readings with this common digit law.

There is also a version on **every** hypothetical sequence of Salem numbers tending to one. With $D,C,K$ fixed and $C>1$, at each sufficiently small $h=\ln\alpha$ take $q=\lceil h^{-1+1/M}\rceil$, where $M$ is a sufficiently large fixed integer depending on those parameters. From $[q,Cq]$ remove at most $O(qg^K)$ integers. Then (4) holds simultaneously for all multisets from the remaining powers, with no prescribed member. We may retain a consecutive interval of at least $g^{-K}$ powers. This statement uses one prime at each base, with $g=qh$.

## Coordinates for nearly coincident nodes

Let $A$ represent multiplication by $X$ in the monomial basis of the real algebra

~~~math
                    \mathbb R[X]\big/\prod_{i=1}^d(X-r_i)
~~~

and let $v$ be the column of one. Then $A^jv$ is the $j$-th coordinate vector, indexing from zero, for $0\le j<d$. Write $T=e^{gA}$. The equality of all readings is equivalent to

~~~math
                         \sum_{j\lt m}c_j T^j v=0 .
~~~

Indeed it says that the analytic function $P(e^{gX})$ has zero jets at the $r_i$, since evaluation and the required derivatives identify the quotient with the product of the truncated Taylor algebras. The derivative of $e^{gX}$ is nonzero at the nodes. We have $\det T=e^H$ and the real functional evaluating at one takes $T^jv$ to $e^{gj}$.

The matrices $A$ range in a compact set with real eigenvalues in $[1,C]$. Uniformly for $s\ge0$,

~~~math
   \|e^{-sA}\|+\|e^{-s A^{\mathsf T}}\|\ll_{D,C}e^{-s/2}.
~~~

Indeed in an orthonormal triangularization the diagonal exponential decays at least as $e^{-s}$. Variation of constants successively up the triangular rows costs only a bounded-degree polynomial in $s$. In the frequency calculations alone use the matrix $B=A^{\mathsf T}$. On frequency space use the squared norm

~~~math
           |\xi|_*^2=\int_0^\infty\|e^{-sB}\xi\|_2^2\,ds .
~~~

It is uniformly comparable with the Euclidean squared norm, by the decay bound and the first small interval of integration. Also $`\frac{d}{ds}|e^{sB}\xi|_*^2=\|e^{sB}\xi\|_2^2`$. Thus the balls $e^{sB}\mathcal B$, where $`\mathcal B=\{|\xi|_*\le1\}`$, increase with $s$, and $`|e^{sB}\xi|_*\ge e^{c s}|\xi|_*`$ for a uniform $c>0$. Denote by $\mathcal B^\circ$ the dual unit ball on state space.

## Phase sums in every direction

For $\xi\in\mathbb R^d$ write $f_\xi(s)=\langle e^{sB}\xi,v\rangle$. On $0\le s\le1$ and for $`\|\xi\|_2\ge1`$ we have, uniformly for subintervals $I$,

~~~math
        \left|\int_I e^{\mathrm i f_\xi(s)}\,ds\right|
                     \ll_{D,C}\|\xi\|_2^{-1/d}.                      \tag{6}
~~~

Here are the details. At every point the derivatives of orders $1,\ldots,d$ have maximum at least $`c_0\|\xi\|_2`$, since $A v,\ldots,A^dv$ are the columns of the uniformly invertible $A$ and $e^{sA}$ is uniformly invertible. Derivatives through order $d+1$ are bounded by $`C_0\|\xi\|_2`$. Partition into a bounded number of short intervals on each of which some fixed derivative of order $j\ge1$ has absolute value at least $`c_0\|\xi\|_2/2`$. For $j=1$ integration by parts using the second derivative gives the desired bound. For higher $j$, on an interval with $|f^{(j)}|\ge M$ split off $|f^{(j-1)}|\le M^{(j-1)/j}$, of length at most $2 M^{-1/j}$ by monotonicity. On either remaining interval use induction for derivative order $j-1$ at the new threshold. When the induction reaches order one the first derivative is monotone, so integration by parts costs at most a constant times its reciprocal lower bound. This proves (6).

For each fixed $A_0>1$, $`g^{-1/16}\le\|\xi\|_2\le g^{-A_0}`$ and $0\le l\le1/g$,

~~~math
     g\left|\sum_{j=0}^{l-1}e^{\mathrm i f_\xi(gj)}\right|
                          \ll_{D,C,A_0}g^{\delta_{A_0}}              \tag{7}
~~~

with a positive exponent. Through $`\|\xi\|_2\le g^{-15/16}`$ use (6) and Riemann error $`O(g\|\xi\|_2)`$. For higher frequencies the [differencing proof (3)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-finite-geometric-sum-estimate) applies verbatim with the new frequency vector $(e^{ghB}-I)\xi$. For $g^{-3/16}\le h\le g^{-1/4}$ its norm is comparable with $`gh\|\xi\|_2`$ by uniform invertibility of $B$ and Taylor expansion. Thus for $`\|\xi\|_2\ge g^{-15/16}`$ the new norm is between $g^{-1/16}$ and $`g^{1/2}\|\xi\|_2`$ as needed.

Write $W(y)=\sum_c w_c e^{\mathrm i cy}$ for symmetric nonnegative weights with $w_0=1$, supported on $[-K,K]$ and satisfying the bounds in (1). For any fixed $A_1$ one has

~~~math
   0<\prod_{j=0}^{k-1}W(f_\xi(gj))\ll_{A_1,D,C,L,K}1
       \quad\left(|\xi|_*\ge1,\quad 0\le k g\le A_1\ln(1/g),
                         \ |\xi|_*\le g^{-A_1}\right).                 \tag{8}
~~~

Indeed the logarithm is $2w_1\sum_j\cos f_\xi(gj)+O(kg^2)$. Group successive indices into blocks of $\lfloor1/g\rfloor$ and one possible last partial block. The starting vectors $e^{sB}\xi$ have norms bounded by a fixed power of $1/g$ and their star norms increase at least geometrically. On blocks whose Euclidean starting norm exceeds $g^{-1/16}$ apply (7), summing over $O(\ln(1/g))$ blocks. Below it the normalized sums cost $`O(\|e^{sB}\xi\|_2^{-1/d}+g^{15/16})`$ by (6) and the Riemann estimate, with the trivial bound for bounded norms. This is summable uniformly, proving (8).

## Comparing anisotropic neighborhoods of zero

Assume for now $W(0)\le e^H$. Start from zero, replacing a state $x$ by $Tx+c v$ with weight $w_c$, and call the measure at step $n$ $\mu_n$. Set $U=\sum_{n=0}^N e^{-\omega n}\mu_n$ with arbitrary finite $N$. For $a\ge0$ put

~~~math
     n_a=\lceil a\ln(1/g)/g\rceil,\qquad
     E_a=U(T^{-n_a}\mathcal B^\circ),\qquad
     J_a=\int_{(T^{\mathsf T})^{n_a}\mathcal B}\widehat U(\xi)\,d\xi .
~~~

The Fourier transform $\widehat U$ is nonnegative by positivity of $W$. Consequently

~~~math
                        E_a\asymp e^{-H n_a} J_a .                   \tag{9}
~~~

To verify this first apply $T^{n_a}$ to the state variable. Use dual linear coordinates taking both unit balls into Euclidean balls of radius one. For an upper bound on the mass of the ball integrate a product of squared sinc functions with Fourier transform supported in a small cube inside the dual ball, bounded below by a positive constant in the original ball. For a lower bound use a product of triangular functions supported on a small cube in the original ball, with nonnegative Fourier transform bounded below on the dual ball. These are the [two kernels of (7)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-positive-fourier-sum-compares-the-masses-of-two-small-intervals) on individual coordinates. The coordinate changes are uniformly bounded in both directions, and the frequency change for $T^{n_a}$ contributes the determinant in (9). The mass of any fixed bounded ball is likewise $O(J_0)$, where $J_0$ denotes the integral at $a=0$.

For $\omega=g^\kappa$ with fixed $\kappa>1$ and fixed $A_2>a_0>\kappa$ we claim

~~~math
       J_0\ll (g/\omega)E_{A_2}+O_g(1),\qquad
                    E_{a_0}\ll E_{A_2}+O_g(1).                       \tag{10}
~~~

All additive $O_g(1)$ errors are independent of $N$. To see this write $M=\widehat U$. We have $M(\xi)\le1+e^{-\omega}W(\langle\xi,v\rangle)M(T^{\mathsf T}\xi)$. Integrate over $\mathcal B$, using $W\le e^H=\det T$. The shell $T^{\mathsf T}\mathcal B\setminus\mathcal B$ has integral of $M$ at least $(e^\omega-1)J_0-O(1)$. Outside $\mathcal B$, through the domain defining $J_{A_2}$, iteration and (8) give $M(\xi)\ll k+M((T^{\mathsf T})^k\xi)$ for $0\le k\le n_{A_2}$. The starting norms and times meet (8) with a sufficiently large fixed $A_1$. Integrate over the shell and average the last $\lfloor1/g\rfloor$ values of $k$ below $n_{A_2}$. Their image shells are disjoint and $e^{-kH}\ll e^{-n_{A_2}H}$ there. This gives the upper bound $O(g E_{A_2})+O_g(1)$, proving the first comparison. The same iteration with $k=n_{A_2}-n_{a_0}$ on the part outside $\mathcal B$ in $J_{a_0}$ gives

~~~math
               E_{a_0}\ll e^{-H n_{a_0}}J_0+E_{A_2}+O_g(1).
~~~

As $H\ge g$ this proves (10).

## Last nonzero digits and the larger gaps

Write $V_a$ for the part of $E_a$ contributed by paths ending with a nonzero digit. We give the changes to the [suffix count (9)–(11)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#counting-the-last-nonzero-digits). With fixed $a>b$ put $L_b=\lceil(b+6)\ln(1/g)/g\rceil$. Read backwards through gaps of at most $L_b$ until $R$ nonzero digits have been read or a larger gap or the beginning intervenes. For $j\le R$ retained digits at positions $1=s_1<\cdots<s_j$ relative to the state $x$ just before them, the condition is

~~~math
             x+\sum_{i=1}^j c_i T^{-s_i}v
                        \in T^{-n_a-s_j}\mathcal B^\circ .           \tag{11}
~~~

Applying the bounded functional of evaluation at one gives the scalar condition with tolerance $O(g^a e^{-g s_j})$. In particular we may use the scalar counting arguments with exponent $a-1$. The state $x$ is bounded in norm by a constant depending only on $D,C,K,R$, since all nonnegative powers of $T^{-1}$ are uniformly bounded.

When $j=R$, the scalar count alone gives $O(g^{2K}J_0)$ for any fixed $K\ge4$, taking $R$ sufficiently large depending only on $K$ and $a\ge4K+22$. In detail, the [fixed shorter bins](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#choosing-the-parameters-independently-of-the-forbidden-relations) of length $\lceil6\ln(1/g)/g\rceil$ use (3) of that proof on scalar powers $e^{-gs}$. The alternatives of many variable positions in one bin and separated variable positions use only their scalar projection. For a fixed starting state the former has weight $O(g^{2K+4})$ and the latter $O(g^{2K+2})$ before allowing logarithmic factors. The number of bins may depend on $b$ but $R$ is fixed before choosing $b$. Sum against the bounded range of $x$ using (9).

For $j<R$ and $x\in T^{-n_b}\mathcal B^\circ$, its projection at one is $O(g^b)$. For the error $g^{3-\epsilon}$ in (1), take the digit cutoff to be two and $b\ge5$. The [two nearly cancelling powers estimate (5)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#two-nearly-cancelling-powers) and the same suffix count give weight $O(g^{3-\epsilon/2})$ per state when $a$ is sufficiently large in terms of $b,\epsilon$. Indeed one digit or two unit digits are impossible, two digits including a double cost $O(g^3)$, and at larger sizes the last two gaps admit $O(g^{-\epsilon/4})$ choices for unit digits or $O(L_b)$ choices when one digit has modulus two. The earlier $j-3$ gaps cost at most $L_b^{j-3}$ choices. To obtain the improved error use the digit cutoff $K$ and (2) with $b\ge B+2$. This case is then impossible, since $R L_b<g^{-2}$ eventually.

The remaining case uses the **whole vector**. Suppose $j<R$ and $x\notin T^{-n_b}\mathcal B^\circ$. There was a preceding nonzero digit, followed by $l\ge L_b$ zeros. Its output $y=T^{-l}x$ lies in $T^{-n_b}\mathcal B^\circ$, since $g(l-n_b)\ge 6\ln(1/g)-g$ and $x$ is bounded. For fixed $y$ and internal data of the suffix at most one $l$ can work. Indeed the dual norm $N_0$ with unit ball $\mathcal B^\circ$ satisfies $N_0(Tz)\ge e^{c g}N_0(z)$, by the contraction estimate for $(T^{\mathsf T})^{-1}$ in the star norm. Two possible values $x=T^l y$ would therefore have values of $N_0(T^{n_b}x)$ differing by at least $e^{cg}-1$ since both exceed one. By (11) the vectors themselves after applying $T^{n_b}$ would be within $2e^{-cg(n_a-n_b)}$ of one another. Take $a-b>3/c$ to contradict this. Thus this case costs $O(g^{1/2} V_b)$ by summing the weights $O_R(g^j L_b^{j-1})$ over $j<R$. Projecting the earlier state onto one coordinate alone would lose this uniqueness.

For the first error take $\kappa=3-\epsilon$, $a_0\ge 6$, and choose successive exponents $a$ large enough as above, each previous one serving as $b$. The bounds just proved yield

~~~math
        V_a\ll g^{3-\epsilon/2}E_b + g^{1/2}V_b + g^8 J_0 .
~~~

Here we used the large suffix bound with $K=4$ even though the available digits have modulus at most two. After eight steps take $A_2$ to be the final exponent in (10). Since $V_{a_0}\le E_{a_0}$ and all $E_b\le E_{a_0}$, we get $V_{A_2}\ll g^{3-\epsilon/2}E_{A_2}+O_g(1)$.

For the improved estimate take $\kappa=K$, fix $R$ as in the large suffix bound, $B=20R^2$ and $a_0\ge\max(B+2,4K+22)$. There are suitable open intervals for (2) by the [differential operator argument](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#finding-suitable-powers). Now $V_a\ll g^{1/2}V_b+g^{2K} J_0$. Use $2K+2$ steps at fixed spacings larger than $3/c+2$ to get $V_{A_2}\ll g^{K+1}E_{A_2}+O_g(1)$ by (10).

In either case a final zero digit contributes at most $e^{-\omega}E_{A_2}$. Adding the initial point and absorbing the estimate for $V_{A_2}$ shows $E_{A_2}=O_g(1)$ uniformly in $N$. The mass at zero at step $m$ is thus $O_g(e^{m\omega})$. Concatenation removes the prefactor, yielding $Z_m(w)\le e^{m\omega}$.

## Restoring the digit tails

For a given $m$ the subgroup generated by $v,Tv,\ldots,T^{m-1}v$ is finitely generated and torsion-free. Integrating the product of $W$ at their angles over its character torus counts the returning words. For the original weights with $W(0)\le e^H$, removing the tail after two or $K$ digits changes the factors by $O(g^3)$ or $O(g^{K+1})$ respectively, and each truncated factor exceeds $1/2$. If $W(0)>e^H$ first replace $W$ by $\widetilde W=1+b(W-1)$, where $b=(e^H-1)/(W(0)-1)$. The ratio $W/\widetilde W$ is at most $W(0)/e^H$ pointwise since $W$ is maximized at zero. This proves (1) and its improvement.

For the signed series apply this up to $z=(e^H-1)/2$ and then use the same ratio comparison with $W(y)=1+2z\cos y$, nonnegative for $z\le1/2$. For the exponential apply the estimate to the normalized Fourier series up to the solution of $t-\ln I_0(t)=H$, which is $O(H)$. Beyond it the log integral increases by at most $m$ times the increase in $t$. This proves (3).

## Realizing all the comparisons at one prime

Fix $D,C,K$ first and select $g=q\ln\alpha$ in an open interval of (2), using powers of Salem numbers tending to one. We can require $q$ as large as desired by decreasing $\ln\alpha$ after specifying the interval. Every multiset in (4) has rates $r_i=a_i/q\in[1,C]$ including one. Thus (3) holds simultaneously. If $b$ is the bit bias and $z=b(1-b)/(b^2+(1-b)^2)$ then at the unit the simultaneous collision probability is $e^{-mu}Z_m(z)$ and $\ln(1+2z)=u$. This proves the lower bound on its negative log per site in (4).

For the matching upper bound the diagonal probability is $e^{-mu}$. Also all the joint ordinary readings number at most

~~~math
                   \exp(mH_S+O_{\alpha,q,D,C}(\ln(2m))).
~~~

Indeed at a given power $\beta=\alpha^a$ of multiplicity $l$, read the Taylor coefficients $P^{(i)}(\beta)/i!$ through $i=l-1$ of a single binary word. They are algebraic integers. Each is bounded at every embedding by $m^{i+1}$ times the maximum of one and the $m$-th power of the conjugate modulus. The product of the expanding moduli is $\alpha^a$, since a power of a Salem number is Salem. Subdivide the embedding box into fixed small real and complex boxes, each containing at most one algebraic integer by the absolute norm. Thus the cost of each coefficient is at most $ma\ln\alpha+O_{\alpha,D}(\ln(2m))$ in log count, as claimed. Cauchy–Schwarz gives the lower probability.

Finally take an arbitrarily large prime at which the minimal polynomial of $\alpha$ has a root $x$, as in the [one-power construction](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#finding-suitable-powers). Choose $C g$ sufficiently small. If any nonzero Taylor reading of a binary difference reduced to zero, it would have log absolute norm at most

~~~math
            m Cg+O_{\alpha,q,D,C}(\ln(2m))<\ln p ,
~~~

contradicting divisibility. The reduced root has order at least $n=\lceil\log_2 p\rceil$ by the same estimate on $\alpha^j-1$ for $1\le j<n$. We can even ensure all $x^a$ in this window have order at least $n$ by applying it to $\alpha^{aj}-1$, since $j Cg\le n Cg$. The finitely many constants in the errors for the counts can be absorbed into $mg^K$ by the choice of prime. This proves (4). Dividing the probabilities gives (5).

To obtain a common sequence, let $D,C,K$ increase through integers, with $D,C\ge1$ and $K\ge4$. Choose each $g$ sufficiently small that the uniform constant multiplying its $K$-th power costs at most $1/g$, then take the prime sufficiently large. This implies (4) and (5) at every fixed order. For the version at each base we give the size of the exceptional set. Fix $R$ sufficiently large for the improved estimate, increasing it if necessary so $R\ge K+1$. Set $M=6R+2K+10$ in the stated choice of $q$. In the variable $u=ah$ on $[g,Cg]$, use (2) with $g$ replaced by $u$, enlarging the lists through $g^{-2}$. The [same exclusion proof](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#finding-suitable-powers) covers the bad set by $O_{R,K}(g^{-2R})$ intervals each of length at most $g^{3R+4}$. Indeed its sublevel cutoff $g^{10R^2}$ exceeds $2(Cg)^{20R^2}$ for small $g$, and the derivative argument needs only $e^{-u}\ge1/2$ throughout this region. Counting points of spacing $h$ excludes at most

~~~math
             O_{R,K}(g^{-2R}(1+g^{3R+4}/h))
                         = O_{R,K}(qg^K)
~~~

powers since $q\asymp g^{1-M}$. There are at most $O_{R,K}(g^{-2R})$ consecutive runs left, hence a run of length $\gg_C qg^{2R}\ge g^{-K}$ for small $g$. For each retained multiset take its least member as the new anchor. Its log is in $[g,Cg]$ and all ratios are in $[1,C]$, so the uniform estimates and simultaneous prime choice apply. The possibility of a Salem sequence with $g\to0$ remains unresolved.
