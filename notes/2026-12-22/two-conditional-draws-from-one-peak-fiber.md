# Two conditional draws from one peak fiber

Let $`y_1,\ldots,y_n`$ be elements of a finite abelian group. On a list $I$ of sites let $`Y_I`$ denote the support of the sum $`Z_I`$ using independent fair bits, with a fresh bit at every occurrence. Put

~~~math
 N(I)=2^{|I|}\max_z\Pr(Z_I=z),\qquad
 I_{\rm col}(I)=\Pr(Z_I=Z'_I),\qquad M(I)=2^{|I|}I_{\rm col}(I)
~~~

using an independent copy. For a uniform ordered pair of disjoint $m$-sets $U,W$, put $V=U\cup W$ and take $2\le m\le n/2$. Write

~~~math
 \Gamma_F=m\ln2-\mathbb E\ln\frac{F(V)}{F(U)F(W)}
       \quad (F=N,M),\qquad
 \delta=\Gamma_N/m,\quad L=\ln(2/\delta).
~~~

Let $`h_j`$ be the mean Shannon entropy in nats of $`Z_I`$ on a uniform $j$-set, taking the entropy at fixed $I$. We prove

~~~math
 \boxed{\begin{aligned}
 0\le\Gamma_M&\ll m\sqrt{\delta L},
 \\ 0\le h_{2m}-h_m&\ll m\sqrt\delta\,L,
 \\ \mathbb E\left|\ln |qY_V|-m\ln2\right|
       &\ll m\sqrt\delta\,L+\Gamma_N\ln(q+1)
                    \qquad(q=1,2,\ldots).
 \end{aligned}}                                                     \tag{1}
~~~

Here $`qY_V`$ is the sum of $q$ copies of $`Y_V`$. All constants are absolute. The first estimate gives a bound also for sums of arbitrarily dependent uniform masks below. The second and third use a stronger form of the first, controlling the collision probability on many copies of the same mask. We apply the third to sharpen the arbitrary-mask bound in (11).

The [entropy comparison by replacements](an-entropy-bound-for-one-peak-split-of-consecutive-powers.md#repeating-the-comparison) pays a transport cost at each replacement. Here we generate all the inputs jointly, counting the entropy deficiency of that single law. Two successive conditional draws give an exact identity in which the intermediate state cancels. The proof of the collision bound uses only counting and the entropy chain rule.

## One fixed set of twice the size

Condition on $V$ and write

~~~math
 g(V)=m\ln2-\ln N(V)+2\mathbb E_{U\mid V}\ln N(U).
~~~

We have $`\mathbb E g(V)=\Gamma_N`$. For each split $N(U)N(W)\le N(V)\le 2^m N(W)$, so

~~~math
  0\le\mathbb E_{U\mid V}\ln M(U)\le
      \mathbb E_{U\mid V}\ln N(U)\le g(V)\le m\ln2 .
~~~

Indeed $1\le M(U)\le N(U)$ by counting pairs with equal sums. The [two-coordinate argument](the-real-linear-constraints-on-a-largest-binary-fiber.md#two-coordinates-at-a-time) gives $g(V)\ge(\ln2)/9$ for $m\ge2$. To recall it, if $N(V)\le(4/5)2^m$ we already have $g(V)\ge\ln(5/4)$. Otherwise expose $m-2$ sites of $U$ and choose four distinct words with the same sum agreeing on those sites by pigeonhole. Each of the two remaining sites must split these words into two equal pairs, with the two partitions different, for the four restrictions to $U$ to be distinct. There are three possible such partitions. If the counts of remaining sites with those partitions are $a,b,c$, then $a+b+c\le m+2$. The probability of distinguishing the four words is at most
$2(ab+ac+bc)/((m+2)(m+1))\le 8/9$. Otherwise $N(W)\ge2$, proving the bound.

Fix a sum $z$ attained by $N(V)$ words and let $X$ be uniform on those words. Write $`X_C`$ for the restricted bit vector on $C\subset V$, and $[v]$ for the reading $`\sum_i v_i y_i`$ of a vector on its indicated sites. Set

~~~math
       D_C=|C|\ln2-\mathsf H(X_C).
~~~

For $`|C|=m`$ each value of $`X_C`$ has at most $N(V\setminus C)$ completions, so

~~~math
   D_C\le m\ln2-\ln N(V)+\ln N(V\setminus C),\qquad
                 \mathbb E_{U\mid V}D_U\le g(V).                    \tag{2}
~~~

The same expectation bound holds at each smaller size by extending a uniform set to a uniform $m$-set, since $`D_C`$ increases under inclusion.

## Canceling the intermediate state

Choose an integer $1\le t\le m$ and let $\ell=\lceil m/t\rceil$. Use a partition of $V$ into $A,T,R$ of sizes $m-\ell,\ell,m$. Choose $t$ subsets $`J_i`$ of $R$ of size $\ell$ covering $R$. For instance take consecutive groups of $\ell$ sites in a cyclic ordering, allowing overlap at the end. Put $`B_i=R\setminus J_i`$. Choose all of these sets first on an abstract template and then relabel its $2m$ sites uniformly onto $V$. All probability statements about draws below are conditional on the relabeling.

Start with a state $`a_0`$ distributed as $`X_A`$. At step $i$ do the following.

1. Draw a word of law $X$ conditional on its restriction to $A$ being $`a_{i-1}`$. Denote its restrictions to $`J_i,T,B_i`$ by $`p_i,u_i,b_i`$.
2. Draw a word of law $X$ conditional on its restriction to $`B_i`$ being $`b_i`$. Denote its restrictions to $`J_i,T,A`$ by $`p'_i,u'_i,a_i`$.

Each draw uses fresh randomness given the specified state. Every whole word drawn has marginal law $X$, by induction, starting from the prescribed marginal on $A$. In particular the construction can be continued after any number of steps. Subtracting the two equations with reading $z$ gives

~~~math
       [a_{i-1}]+[p_i]-[p'_i]=[a_i]+[u'_i]-[u_i].
~~~

The signed reading of the input vector $`(a_0,p_1,p'_1,\ldots,p_t,p'_t)`$ therefore belongs to a set of size at most

~~~math
                     2^{m-\ell}(2t+1)^\ell,                         \tag{3}
~~~

since only the last state and coefficients in $[-t,t]$ on $T$ are needed.

The joint deficiency of the input vector from uniform bits is bounded by

~~~math
          D_A+\sum_{i=1}^t(D_{A\cup J_i}+D_{B_i\cup J_i}).
~~~

Indeed the entropy of $`p_i`$ given earlier inputs is at least its entropy given those inputs and the current state. By the fresh conditional draw and the state marginal this last entropy is exactly
$`\mathsf H(X_{J_i}\mid X_A)\ge\ell\ln2-D_{A\cup J_i}`$. The same argument with $`B_i`$ applies to $`p'_i`$. This proves the bound by the chain rule, without any assumption on independence of successive states. By (2) we can fix a relabeling giving total deficiency at most $(2t+1)g(V)$.

Now use **independent fair bits** at all input occurrences for this fixed relabeling. Their signed sum lands in the set in (3) with probability at least $\exp(-(2t+1)g(V))$. Indeed the number of input vectors mapping there is at least the exponential of the joint entropy just bounded. By Cauchy–Schwarz the collision probability under the fair law is at least

~~~math
          2^{-m+\ell}(2t+1)^{-\ell}\exp(-2(2t+1)g(V)).
~~~

Every site outside $T$ occurs at least once. Negating a fair bit just translates its law. Independent addition cannot increase the collision probability, by convexity of the squared $\ell^2$ norm under mixtures of translates. Thus $`I_{\rm col}(V\setminus T)`$ has at least this lower bound. Two independent fair words agree on $T$ with probability $2^{-\ell}$. This proves the pointwise estimate

~~~math
   \boxed{\quad -\ln I_{\rm col}(V)\le
      m\ln2+\ell\ln(2t+1)+2(2t+1)g(V).\quad}                         \tag{4}
~~~

The lower bound $`\Gamma_M\ge0`$ follows from $`I_{\rm col}(V)\le I_{\rm col}(W)`$ and $M(U)\ge1$. For the upper bound use

~~~math
 \begin{aligned}
 \Gamma_M
  &=\mathbb E(-\ln I_{\rm col}(V))-m\ln2+2\mathbb E\ln M(U)
  \\ &\le\ell\ln(2t+1)+(4t+4)\Gamma_N .
 \end{aligned}                                                      \tag{5}
~~~

Take $t=\lceil\sqrt{L/\delta}\rceil$. This is at most $m$ for sufficiently large $m$ because $\delta\ge(\ln2)/(9m)$. We have $\ln(2t+1)\ll L$ and $\ell\le2m/t$. This proves the first line of (1), with bounded $m$ covered by increasing the constant.

## Arbitrary dependence between masks

For any uniform $m$-sets $`U_1,\ldots,U_r`$ with any joint law, the [collision estimate (11)](the-frequency-band-at-a-nearly-sharp-collision-split.md#arbitrarily-dependent-copies-of-a-sample) gives

~~~math
 \begin{aligned}
 R_r&=1+r\Gamma_M\ln(2+m/(r\Gamma_M)),
 \\ \mathbb E\left|\ln |Y_{U_1}+\cdots+Y_{U_r}|-m\ln2\right|
  &\ll R_r\ln(2+rm/R_r)
    \ll r m\sqrt{\delta}\,L^{5/2}.
 \end{aligned} \tag{6}
~~~

Use the continuous convention at zero. Indeed both functions $x\mapsto x\ln(2+c/x)$ are increasing, so we may insert the upper bound on $`\Gamma_M`$ from (1) and then $`R_r\ll r m\sqrt{\delta}\,L^{3/2}`$, using $m\delta\gg1$. For $r=2$ and disjoint masks this already gives a Shannon bound of the same order, since $`h_m\ge m\ln2-\mathbb E\ln N(U)\ge m\ln2-\Gamma_N`$.

## Many copies of the same sites

Write $rV$ for the list of $r$ copies of $V$. For any integer $r\ge1$ the preceding process gives

~~~math
 \boxed{\quad
 -\ln I_{\rm col}(rV)\le (m-\ell)\ln2+
      \ell\ln((4rt+2)(r+1))+2(4rt+2)g(V).
 \quad}                                                            \tag{7}
~~~

First run the $t$ steps above $r$ times, returning to a state on $A$ after each pair of draws. Then make **one** further draw conditional on the state on $A$, with input on $`J_1`$, output on $T$ and new state on $`B_1`$. With $`B_1`$ now in the role of $A$ and $`A\cup J_1`$ in the role of $R$, run $r$ rounds of $t$ pairs covering this new reservoir. Keep the same $T$ throughout. Choose the second covering also on the template before relabeling.

There are $b=4rt+1$ single draws. For draw $j$ the old and new states $`v_{j-1},v_j`$, input $`p_j`$ and output $`u_j`$ satisfy

~~~math
         [v_{j-1}]+[p_j]+[u_j]+[v_j]=z.
~~~

Sum with signs $(-1)^{j-1}$. The reading of the initial state plus the signed inputs is determined by the last state, a fixed translate and the signed coefficients on $T$, each having at most $b+1$ possible values. The entropy calculation still gives a relabeling with input deficiency at most $(b+1)g(V)$ including the initial state. Every site outside $T$ occurs at least $r$ times among the inputs since the two reservoirs cover $V\setminus T$. Thus the same fair-law argument bounds the collision probability on $r(V\setminus T)$ below by
$2^{-m+\ell}(b+1)^{-\ell}\exp(-2(b+1)g(V))$. On $rT$ the independent sums have at most $(r+1)^\ell$ values, giving collision probability at least $(r+1)^{-\ell}$. Requiring collisions on both parts proves (7).

## The support and Shannon estimates

Choose $r=\lceil C L\rceil$ with a sufficiently large absolute $C$, and $t=\lceil\delta^{-1/2}\rceil$. Again we may assume $m$ large enough that $t\le m$. Averaging (7) gives

~~~math
            \mathbb E(-\ln I_{\rm col}(rV))
                  \le m\ln2+O(m\sqrt\delta\,L).                     \tag{8}
~~~

Here we use the integer relation lattice $`\Lambda_V`$ on a **single** copy of $V$. Fix $\tau$ sufficiently large and absolute, and let $`P\subseteq\Lambda_V`$ be a largest-rank minimizer of
$\ln\det P+k\ln\tau$, where $`k=2m-\mathop{\mathrm{rank}}P`$ and determinants are covolumes in the real spans. The [rank bound (5) for separate minimizers](the-real-linear-constraints-on-a-largest-binary-fiber.md#a-rank-bound-without-exact-labels) gives $`\mathbb E k\ll\Gamma_N`$.

We claim that

~~~math
     (1-C_1e^{-c_1r})\ln\det P\le-\ln I_{\rm col}(rV)                \tag{9}
~~~

with constants depending only on $\tau$ and $r$ sufficiently large. In normalized character measure the collision integral has integrand $`\prod_{i\in V}\cos^{2r}(\pi v_i)`$, where $`\chi(y_i)=e^{2\pi\mathrm i v_i}`$. With $`\|v\|`$ denoting distance to the nearest integer, each factor is at most $`e^{-r\pi^2\|v_i\|^2}`$ by integrating $\tan u\ge u$ on $[0,\pi/2)$. For $s^2=r/2$ this is bounded above by the characteristic function at $`v_i`$ in turns of the normalized discrete Gaussian $`g_s(j)\propto e^{-j^2/(2s^2)}`$. Indeed after Poisson summation, translate $`v_i`$ to its nearest representative and pair the summands with opposite integer indices, using $\cosh u\ge1$. Fourier inversion then gives $`I_{\rm col}(rV)\le g_s^{\otimes 2m}(\Lambda_V)`$. The [Gaussian estimate (5)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) gives (9), even with the additional term $k(\ln\tau-1)$ on the left. Choose $C$ after $\tau$ so that $`C_1e^{-c_1r}\le\delta/2`$. Equations (8) and (9) yield

~~~math
             \mathbb E\ln\det P\le m\ln2+O(m\sqrt\delta\,L).         \tag{10}
~~~

For completeness, the [projected cube bound (10)](the-frequency-band-at-a-nearly-sharp-collision-split.md#from-this-band-to-rank-and-support) for digits from $0$ through $q$ gives

~~~math
        \ln|qY_V|\le\ln\det P+k\ln(q+1)+\tfrac12\ln\binom{2m}k.
~~~

Indeed project off the real span of $P$ and let $`P_0`$ be its integer saturation. The projected integer lattice has covolume $`1/\det P_0`$, by completing a basis of $`P_0`$ to an integer basis before projection. Each projected point has at most $`[P_0:P]`$ readings. The projected unit cube has volume at most $\binom{2m}k^{1/2}$ by the zonotope volume formula and Cauchy–Binet on the orthonormal projection rows. For each coset of the sublattice generated by any $k$ independent projected coordinate vectors, pack the corresponding half-open parallelepipeds at projected points of the digit box. They fit in the projected cube of side $q+1$. Summing over the cosets and multiplying by $`[P_0:P]`$ gives the bound, also valid at $k=0$.

Finally $`\mathbb E\ln\binom{2m}k\ll\Gamma_N L`$ by concavity and the rank bound. For the negative part use $`\ln|qY_V|\ge m\ln2-\ln N(U)`$ and $`\mathbb E\ln N(U)\le\Gamma_N`$. This proves the third line of (1). Independent addition and the earlier lower bound for $`h_m`$ give $`0\le h_{2m}-h_m\le\mathbb E\ln|Y_V|-m\ln2+\Gamma_N`$, proving the remaining line.

## Sharing an independent mask

We can remove the extra logarithms of (6). With the same arbitrary joint law of the $r$ uniform $m$-sets, for any positive integers $`q_j`$ we have

~~~math
 \boxed{\quad
 \mathbb E\left|\ln|q_1Y_{U_1}+\cdots+q_rY_{U_r}|-m\ln2\right|
       \ll r m\sqrt\delta\,L+\Gamma_N\sum_{j=1}^r\ln(q_j+1).
 \quad}                                                            \tag{11}
~~~

Take a uniform $m$-set $`U_*`$ independent of all the specified sets. Put $`B=Y_{U_*}`$ and $`A_j=q_jY_{U_j}`$. The elementary inequality

~~~math
            |A_1+\cdots+A_r|\,|B|^r
                 \le |r B|\prod_{j=1}^r |A_j+B|
~~~

follows by fixing a representation $`a_1+\cdots+a_r`$ for each element of the sumset. Given this element and any $`b_1,\ldots,b_r\in B`$, record $`\sum b_j`$ and all $`a_j+b_j`$. These determine the sum, its chosen representation and all the $`b_j`$.

For each $j$ separately the law of $`U_j\cup U_*`$ is permutation invariant by independence. Extend it uniformly to size $2m$ to obtain a uniform $`V_j`$. Then $`A_j+B\subseteq(q_j+1)Y_{V_j}`$. Also $`rB\subseteq rY_{V_*}`$ for a uniform extension $`V_*`$ of $`U_*`$ to size $2m$. Applying (1), using $`\mathbb E\ln |B|\ge m\ln2-\Gamma_N`$ and $\ln(r+1)\le r\ln2$, proves the upper bound on the mean logarithm. Its negative deviation below $m\ln2$ is at most $`\ln N(U_1)`$, as required.

These estimates improve the exponent for the increase in entropy between the two sample sizes. They still allow the normalized peak deficit to tend to zero.
