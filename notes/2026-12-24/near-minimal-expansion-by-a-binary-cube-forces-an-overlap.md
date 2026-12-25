# Near-minimal expansion by a binary cube forces an overlap

## A translated cube containing many points

For an integer $r\ge1$ put $`C_r=\{0,\ldots,r-1\}^m`$. Fix integers $s,q\ge2$, set $b=s+q-1$ and let $p=s/b$. All entropies use natural logarithms.

**Theorem.** Let $A\subset\mathbb Z^m$ be finite and nonempty. Suppose for some $E\ge0$,

~~~math
                  |A|\ge s^m e^{-E},\qquad |A+C_q|\le b^m e^E .
~~~

Then

~~~math
       \boxed{\displaystyle\max_z |A\cap(z+C_s)|
                           \ge s^m\exp(-C_{s,q}E).}          \tag{1}
~~~

The constant depends only on the two alphabets. For an abelian group $G$ suppose $\pi:\mathbb Z^m\to G$ is additive and injective on $[0,L]^m\cap\mathbb Z^m$, where $L\ge\max(s-1,q-1)$. If $A\subseteq G$ satisfies the same hypotheses with $\pi(C_q)$ as summand, then for each positive integer $R$ with $R+q-2\le L$,

~~~math
 \boxed{\displaystyle
   \max_{z\in G}|A\cap(z+\pi(C_s))|
      \ge s^m \exp\!\left(-C_{s,q}(E+\gamma)\right),
                   \qquad \gamma=m\ln(1+(q-1)/R).}                  \tag{2}
~~~

In particular two binary cubes of size $2^m$ with sumset of size at most $3^m\exp(o(m))$, one of which admits such a lift with $L\to\infty$, have translates overlapping in $2^{m-o(m)}$ elements. The [exact expansion argument](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#addition-of-a-cube-with-a-large-injective-box) treats equality. Here the excess in the logarithm may grow with the dimension. The proof below bounds the logarithmic cost of fixing one translate linearly in that excess.

## One-dimensional entropy and the cost of points outside an interval

For any finitely supported law $P$ on $\mathbb Z$ choose a channel sending each input $i$ to one of $i,i+1,\ldots,i+q-1$, with the probabilities chosen to maximize the output entropy. Let $U$ have law $P$ and $V$ denote the output. Write $r_j=\Pr(V=j)$, $M=\max_j r_j$, and

~~~math
        w_i=\min_{0\le a\lt q}r_{i+a},\qquad W=\sum_i w_i .
~~~

A maximizer exists by compactness. Each row of positive input probability sends only to positions of minimum output probability in its allowed interval. Otherwise moving a small amount of its mass from a higher to a lower output probability strictly increases entropy. This also covers a zero output probability. Consequently $r_V=w_U>0$ almost surely.

For $0<t<M$ the set $`S_t=\{j:r_j>t\}`$ is a union of integer intervals of length at least $q$. Indeed every $j$ in the set receives mass from an input whose entire allowed interval is in the set. Let $c(t)$ be the number of its connected components in the integer line. Counting the length-$`q`$ intervals within $S_t$ and integrating gives

~~~math
             W=\int_0^M (|S_t|-(q-1)c(t))\,dt
                      \le 1-(q-1)M .
~~~

Since $H(V)=-\sum_i P_i\ln w_i$, nonnegativity of the relative entropy of $P$ from the law $w/W$ gives $H(V)\ge H(U)-\ln W$. Also $M\ge e^{-H(V)}$. Thus

~~~math
     e^{H(V)}\ge e^{H(U)}+q-1,\qquad
     D=H(V)-\ln b-p(H(U)-\ln s)\ge0 .                             \tag{3}
~~~

The last step takes the tangent to $f(h)=\ln(e^h+q-1)$ at $\ln s$.

There is an interval $I$ of $s$ consecutive integers such that the label $Z$ which is a common symbol on $U\in I$ and the exact input $U$ otherwise satisfies

~~~math
                           H(Z)\le C_{s,q}D .                        \tag{4}
~~~

Here it matters that even rare values far from the interval are accounted for individually.

To prove this, $H(V)\ge H(U)$ gives $H(U)\le(D+\ln b-p\ln s)/(1-p)$. Thus any $I$ suffices if $D$ is bounded away from zero by a constant depending only on the alphabets. For small $D$ the strict convexity of $f$ gives $H(U)\to\ln s$ and $H(V)\to\ln b$ as $D\to0$, since $f$ minus the indicated tangent tends to infinity at infinity. Moreover,

~~~math
 0\le 1-(q-1)e^{-H(V)}-W
     \le 1-(q-1)e^{-H(V)}-e^{H(U)-H(V)}
     =1-e^{f(H(U))-H(V)}\le D .
~~~

It follows that $M-e^{-H(V)}\le D/(q-1)$ and $`\int_0^M(c(t)-1)\,dt\le D/(q-1)`$. In particular $M\to1/b$ and

~~~math
                     \sum_{r_j>0}r_j\ln(M/r_j)
                        =H(V)+\ln M\ll_{s,q} D .                    \tag{5}
~~~

Let $`S=\{j:r_j>M/2\}`$. Outside $S$ the total mass and the sum of $-r_j\ln r_j$ are $O_{s,q}(D)$, by (5) and $M\to1/b$. On $S$, each $r_j=M+O_{s,q}(D)$ by the same inequality. For sufficiently small $D$ the set therefore has exactly $b$ points. It is consecutive, since $S_t=S$ throughout $M/3\le t\le 2M/3$ and the integral of $c(t)-1$ tends to zero. These estimates also hold for $D=0$ by the equalities above.

The $i$ whose full allowed interval lies in $S$ form an interval $I$ of length $s$. The event $U\in I$ is the event $V\in S$ almost surely since $r_V=w_U$. To encode $Z$, collapse the outputs in $S$ to one symbol and record the others exactly. The entropy of this record is $O_{s,q}(D)$ by the preceding tail bound. On $V\notin S$ also specify $V-U$ at conditional cost at most $\ln q$. This proves (4).

## The entropy of projections

Take $X$ uniform on $A\subset\mathbb Z^m$. Write $a_j$ for the average entropy of $X_J$ over the $j$-element subsets of the coordinate indices. Thus $a_0=0$, $a_m=\ln|A|$, and $a_{j+1}-a_j$ is the average conditional entropy $H(X_i\mid X_J)$ over those $J$ and a uniform extra coordinate $i$. These increments are nonincreasing by conditioning on one more coordinate.

By adding the length-$`q`$ intervals successively as in the [projection inequality (3)](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#addition-of-a-cube-with-a-large-injective-box), each nonempty integer line gains at least $q-1$ points. Applying this also on the coordinate projections gives

~~~math
        |A+C_q|\ge\sum_{J}(q-1)^{m-|J|}|\mathop{\rm pr}_J A|
                \ge\sum_{j=0}^m\binom mj(q-1)^{m-j}e^{a_j}.
~~~

For $N$ binomial with parameters $m,p$, division by $b^m$ and Jensen give $\mathbb E(a_N-N\ln s)\le E$. Put $g_j=a_j-(j/m)a_m$. Concavity gives $g_j\ge0$. Since $a_m\ge m\ln s-E$,

~~~math
            a_m\le m\ln s+E/p,\qquad
                     \mathbb E g_N\le(1+p)E .
~~~

For any $0<j<m$, concavity on either side of $j$ yields $g_i\ge i(m-i)g_j/m^2$ for every $i$. Taking expectation at $N$ gives $g_j\ll_{s,q}E$ since $p(1-p)(1-1/m)\ge p(1-p)/2$ when $m\ge2$. This bound is automatic at the endpoints. Thus uniformly

~~~math
             a_j=j\ln s+O_{s,q}(E),\qquad
       a_{k+1}-a_k\le \ln s+O_{s,q}(E/(k+1)) \quad(0\le k\lt m),      \tag{6}
~~~

where the increment is bounded above by $a_{k+1}/(k+1)$.

## Conditional channels in groups of doubling size

Split a uniform random permutation of the coordinates into halves $H_1,H_2$ of sizes $\lfloor m/2\rfloor,\lceil m/2\rceil$. Ignore any empty half. Within each half start with a singleton group. After $k>0$ positions, take a group of size $\ell=\min(k,h-k)$ where $h$ is the size of that half. Continue until there are no positions left. In every group $B$ let $J$ denote the prefix of length $k$ in that same half. Thus for the first group $k=0$ and $\ell=1$.

Write $d_i=a_i-a_{i-1}$. For $1\le h\le\lceil m/2\rceil$ we have

~~~math
                      0\le a_h-hd_h\ll_{s,q} E .                    \tag{7}
~~~

Indeed $d_h\ge(a_m-a_h)/(m-h)\ge\ln s-O_{s,q}(E/m)$ by (6) for $m\ge2$, and for $m=1$ the difference in (7) vanishes.

Fix a permutation for the moment. The conditional total correlation in one group is

~~~math
             T_B=\sum_{i\in B}H(X_i\mid X_J)-H(X_B\mid X_J)\ge0 .
~~~

Averaged over the permutation, this equals

~~~math
    \ell d_{k+1}-(a_{k+\ell}-a_k)
         =\sum_{j=k+1}^{k+\ell-1}(k+\ell-j)(d_j-d_{j+1}).
~~~

The first group gives zero. For each subsequent group $k+\ell-j\le j$, and the ranges of summation are disjoint. Summing in the half gives at most $\sum_{j=1}^{h-1}j(d_j-d_{j+1})=a_h-hd_h$. Therefore $\mathbb E\sum_B T_B\ll_{s,q}E$. The average mutual information between the halves is also $O_{s,q}(E)$ since it is $a_{|H_1|}+a_{|H_2|}-a_m$.

For every group $B$ and every possible value of $X_J$, use the one-dimensional channels of (3) on the conditional marginals of $X_i$ for $i\in B$. All channel randomness is independent given $X$. Let $V$ denote the full output. For fixed permutation set

~~~math
       D_i'=H(V_i\mid X_J)-\ln b-p(H(X_i\mid X_J)-\ln s)
                        \qquad(i\in B) .
~~~

This is the average deficit (3) over values of the prefix. Conditional on that prefix, total correlation cannot increase under independent channels. This follows by data processing of relative entropy against the product of the marginals. Thus

~~~math
   \sum_{i\in B}D_i'
    \le H(V_B\mid X_J)-\ell(\ln b-p\ln s)-p H(X_B\mid X_J)
                                        +(1-p)T_B .
~~~

Within one half, $V_B$ and $V_J$ are conditionally independent given $X_J$, so $H(V_B\mid X_J)\le H(V_B\mid V_J)$. Sum over groups and use the chain rule separately in the two halves. The two output halves are produced by independent channels from their respective input halves. Their mutual information is at most $I_0=I(X_{H_1};X_{H_2})$. Since $V$ is supported on $A+C_q$ this gives

~~~math
  \begin{aligned}
     \sum_i D_i'
      &\le \ln|A+C_q|-m(\ln b-p\ln s)-p H(X)
                       +(1-p)\left(I_0+\sum_B T_B\right),
        \\ \mathbb E\sum_i D_i' &\ll_{s,q}E .
  \end{aligned} \tag{8}
~~~

The intervals from (4) may still depend on earlier coordinates. Recording these coordinates in full could cost order $m$ even when $E$ is very small. We next remove this dependence.

## Replacing the prefixes at a total information cost of order E

For each permutation construct an auxiliary vector $Z$ after sampling $X$. Process the groups in each half in order, using independent random seeds. For group $B$ with prefix $J$, let $F$ denote the remaining positions in the same half after $B$. Draw $Z_B$ from the law of $X_B$ conditional on

~~~math
                         X_J=Z_J,\qquad X_F=x_F ,
~~~

where $x_F$ is the actual sampled value. In this draw use only the auxiliary prefix and the actual future in this half. In particular the current value $x_B$ is ignored.

Before any step the tuple $(Z_J,X_B,X_F)$ has exactly the original joint law of that half. This is true at the first step. Replacing $X_B$ by the indicated conditional draw preserves that joint law, proving the assertion inductively. Thus each $Z$ half has the correct marginal law. More importantly, $(Z_J,X_i)$ has the original law of $(X_J,X_i)$ for $i\in B$.

Compare the joint law of $(X,Z)$ to the law in which $X$ is unchanged and $Z$ is sampled independently of $X$ with independent halves, each having the correct marginal law. For fixed permutation the chain rule for relative entropy gives the exact cost

~~~math
                       \sum_B I(X_B;X_F\mid X_J).
~~~

Indeed the conditional law of $Z_B$ given the full input and all previously drawn groups uses $Z_J,X_F$, while the comparison law uses only $Z_J$. Taking the expectation of their log likelihood ratio gives the stated term by the preserved joint law. The average over permutations of the contribution of one half is

~~~math
    \sum_B (a_{k+\ell}-a_k+a_{h-\ell}-a_h)
               \le a_h-\sum_B\ell d_h=a_h-hd_h\ll_{s,q}E ,          \tag{9}
~~~

using (7). The sum here is over the groups of that half.

Finally compute the label $W_i$ of (4) for the actual $X_i$ using the interval specified by the auxiliary prefix $Z_J$. By the preserved law and (4),

~~~math
             H(W_i\mid Z_J)\le C_{s,q}D_i'.
~~~

Let $W$ be the vector of these labels. For fixed permutation, compare the law of $(X,Z,W)$ with the product of the original law of $X$ and the actual joint law of $(Z,W)$. Its relative entropy is

~~~math
     I(X;Z,W)\le I(X;Z)+\sum_i H(W_i\mid Z_{J(i)}) ,
~~~

where $J(i)$ is the prefix in the group of $i$. The first term is bounded by the preceding relative entropy with independent halves, since replacing the true marginal of $Z$ by another law only adds the relative entropy of those marginals. By (8) and (9) fix a permutation with $I(X;Z,W)\ll_{s,q}E$.

For each value of $(Z,W)$ the original $X$ belongs to a specified translate of $C_s$. Indeed each coordinate is either known exactly or confined to its specified interval. This event has probability one under the joint law. Its probability under the product law is at least $\exp(-I(X;Z,W))$ by data processing to the event indicator. Some fixed translate thus captures at least $\exp(-C_{s,q}E)$ of the uniform mass of $A$. This proves (1).

## Localization in an arbitrary abelian group

Take $A,\pi$ as in (2) and put $A_z=A\cap(z+\pi(C_R))$. The enlargement by $\pi(C_q)$ lifts injectively on each such box. Each output lies in at most $(R+q-1)^m$ enlarged boxes. The projection estimate with $a_j\ge(j/m)a_m$ gives $|F+C_q|\ge(|F|^{1/m}+q-1)^m$ for every nonempty finite $F\subset\mathbb Z^m$. By the tangent inequality used in (3) this is at least $b^m(|F|/s^m)^p$. Consequently,

~~~math
       (R+q-1)^m |A+\pi(C_q)|
               \ge b^m\sum_z (|A_z|/s^m)^p,\qquad
              \sum_z |A_z|=R^m |A| .
~~~

With $`a_*=\max_z |A_z|`$ the right-hand side of the first inequality is at least $`b^m(a_*/s^m)^{p-1}R^m|A|/s^m`$. Hence $`a_*\ge s^m\exp(-(2E+\gamma)/(1-p))`$. Lift a maximizing $A_z$ to the integer box. Its enlarged set has size at most $b^m e^E$, so (1) with loss $(2E+\gamma)/(1-p)$ proves (2) upon mapping back.

For the binary conclusion one can take $R=L$. If both cubes lift injectively on $[0,L]^m$, the overlap after translation gives a bijection between subsets of the two Boolean cubes of size at least $2^m\exp(-C(E+\gamma))$. This bijection preserves in both directions every equality between two sums of the same number of points up to $L$ terms per side. Indeed translations cancel, and sums of that length lift uniquely on either cube.

## The affine dimension of the overlap graph

Let $`U\subseteq\{0,1\}^m`$ be nonempty and $`f:U\to\{0,1\}^m`$ any map preserving equalities of sums through order $L$. This means that whenever $1\le t\le L$ and two $t$-tuples of points of $U$ have the same sum, their images have the same sum as well. Repetition is allowed. Put

~~~math
    e=m-\log_2 |U|,\qquad
    r=\dim_{\mathbb Q}\mathop{\rm aff}\{(x,f(x)):x\in U\}.
~~~

For $L\ge264m$ define

~~~math
       j=\left\lceil\log_2(32m)\right\rceil,\qquad
       \ell=\left\lfloor\log_2\big(L/(66m)\big)\right\rfloor .
~~~

Then $\ell\ge2$ and

~~~math
                  \boxed{r\le m+\frac{j+1}{\ell-1}e.}               \tag{10}
~~~

In particular the coefficient of $e$ on the right is at most $1/\eta+o_\eta(1)$ if $L\ge m^{1+\eta}$ for any fixed $\eta>0$. There is no dimension-dependent additive error.

Translate the graph by one of its points to obtain $A_0\subset\mathbb Z^{2m}$ containing zero. Let $tA_0$ denote the sum of $t$ copies of this set. For all $1\le t\le L$, projection to the first $m$ coordinates is injective on $tA_0$, so

~~~math
                         |tA_0|\le (t+1)^m .                         \tag{11}
~~~

Let $\Lambda$ be the additive group generated by $A_0$. It is free of rank $r$. The image $B$ of $A_0$ in $\Lambda/2\Lambda$ consists of $|U|$ distinct points, since the original input bits distinguish them modulo two even in the ambient lattice. The image contains zero and spans this binary space.

Suppose $r>m$ and set $h=r-m+e\ge1$. We claim that every element of $\Lambda/2\Lambda$ is a sum of at most $15h$ elements of $B$. Let $k$ be the maximum over elements of their shortest length, and choose a shortest representation of length $k$. Its summands are linearly independent, since any dependence would cancel a nonempty subset. In particular $k\le r\le2m$. In each coset of their span, any two points of $B$ differ in at most two of the chosen basis coordinates. Otherwise the subset of at least three summands giving their difference could be replaced by those two points. Thus each nonempty such intersection lies in a radius-two ball about one of its points, giving

~~~math
             2^{m-e}=|B|\le 2^{r-k}\left(1+k+\binom{k}{2}\right).
~~~

For $k\ge16$ the logarithm to base two of the parenthesis is at most $2\log_2 k\le k/2$, so $k\le2h$. For $k\le15$ use $h\ge1$. This proves the claim.

Since $0\in B$, $kA_0$ meets every class modulo $2\Lambda$. Adding one representative from each class to the dilate $`\{2a:a\in tA_0\}`$ gives disjoint translates. Consequently

~~~math
                     |(2t+k)A_0|\ge 2^r |tA_0| .                   \tag{12}
~~~

Start with $t_0=2^j-1$. Then $|t_0A_0|\ge |U|^j$, since the sums $\sum_{i=0}^{j-1}2^i a_i$ for $a_i\in A_0$ are distinct by reading their successive residues in $\Lambda/2\Lambda$ and dividing by two. Set $t_{i+1}=2t_i+k$. We have

~~~math
    t_\ell+1=2^{j+\ell}+(2^\ell-1)(k-1)
         \le 2^\ell(2^j+2m)\le L .
~~~

Applying (11) and (12) yields

~~~math
     j(m-e)+\ell r
       \le m(j+\ell)+m\log_2(1+k/2^j)
       \le m(j+\ell)+\frac{k}{32\ln 2}
       \le m(j+\ell)+h .
~~~

Rearrangement proves (10), which is immediate for $r\le m$.

## Consequences for two blocks of powers

Consider the two intervals of length $m=D-1$ in the [first-collision theorem](an-exact-sumset-bound-for-disjoint-blocks-at-the-first-collision.md#ordinary-sums-at-every-prime). Take $m\ge7$. With $C_2$ the binary cube, write their sumsets as $B_i=\pi_i(C_2)$ for $i=1,2$. Both maps are injective on $[0,m^4]^m\cap\mathbb Z^m$ by the first-collision definition. If $|B_1+B_2|\le3^m\exp(E)$ for $E\ge0$, take $L=R=m^4$ in (2). The resulting overlap graph is defined by

~~~math
               \pi_1(x)=z+\pi_2(f(x)),\qquad x\in U\subseteq C_2 .
~~~

Since $\gamma\le m^{-3}$, the graph has $e=m-\log_2|U|\ll E+m^{-3}$. The preceding lifting argument verifies every equality required by (11). Also $m^4\ge264m$ for $m\ge7$, so (10) gives

~~~math
            r\le m+(1/3+o(1))e\qquad (m\to\infty).                 \tag{13}
~~~

There is a large subset on which $f$ agrees with a single rational affine map. In fact if $a$ is the affine dimension of $U$, one can select $a$ input coordinates that distinguish all its points, so $a\ge m-e$. On the graph these coordinates can be completed with $r-a$ output coordinates to an affine coordinate system on its span. Fix a most frequent pattern on the latter coordinates. Every remaining output coordinate is then rational affine in the selected input coordinates, on a domain of size at least $2^{m-e-(r-a)}$. By (10) the number of bits lost from $m$ is at most $(2+(j+1)/(\ell-1))e$.

Thus a logarithmic sumset excess $E=o(m)$ forces a partial affine identification on $2^{m-o(m)}$ input words. The argument used only the two injective boxes. It applies also to two arbitrary disjoint position sets satisfying those same digit hypotheses.
