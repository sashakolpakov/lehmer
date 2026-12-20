# Moments of the number of colourings of an equal sum

## A finite bound from a cube of frequencies

Use the [two-colour experiment](two-colours-for-an-equal-sum-and-doubling-the-interval.md#an-equivalent-question-without-a-crossing). Write $A(m,h)$ for the number of equal-sum pairs of ordered lists of length $h$ using $1,x,\ldots,x^{m-1}$ modulo a prime $p$, with repetitions allowed. The multiplier $x$ is nonzero. Let $T$ count colourings with equal red sums and equal red lengths, and let $`T_*`$ count colourings requiring only equal red sums. Take expectations under the uniform law on the returning pairs. Put $M(m,h)=A(m,h)/m^{2h}$.

For every integer $r\ge1$ we have

~~~math
 \boxed{\displaystyle
      \mathbb E T^r\le\mathbb E T_*^r
       \le \left(\frac{2^r}{r+1}\right)^{2h}
                     \frac{A((r+1)m,h)}{A(m,h)} .}                   \tag{1}
~~~

A companion lower bound holds for **every real** $r>0$ and every $1\le b\le m$,

~~~math
 \boxed{\displaystyle
      \mathbb E T_*^r\ge\mathbb E T^r
        \ge\frac{A(b,h)}{A(m,h)}
                 \left(\binom{2h}h M(b,h)\right)^r .}                \tag{2}
~~~

These bounds apply to all positive widths and lengths, with no order restriction.

For (1) let $F(a)=\sum_{i<m}\exp(2\pi\mathrm i a x^i/p)$ and use independent uniform frequencies $\xi_0,\ldots,\xi_r$ modulo $p$. Counting $r$ colourings simultaneously gives

~~~math
      A(m,h)\mathbb E T_*^r
          =\mathbb E\left|\sum_{s\in\{0,1\}^r} F(\xi_0+s\cdot\xi)\right|^{2h},
                   \qquad \xi=(\xi_1,\ldots,\xi_r).
~~~

The vector $s$ records the colour of one slot in every colouring. In the expansion, averaging $\xi_0$ imposes equality of total sums and averaging each other frequency imposes equality of the corresponding red sums.

Take one uniform vertex of the cube and all $r$ neighbours at distance one. Each vertex appears in this random set with probability $(r+1)/2^r$. The frequencies at the chosen vertices are independent uniform conditional on the chosen set with its marked centre. Indeed subtracting the centre frequency from the others recovers $\xi_1,\ldots,\xi_r$ up to known signs. By Jensen's inequality the right hand side is at most

~~~math
      \left(\frac{2^r}{r+1}\right)^{2h}
        \mathbb E\left|\sum_{i=0}^r F(\xi_i)\right|^{2h}.
~~~

This last moment counts list pairs with a label in $[0,r]$ on each slot and with equal sums separately in each label. Translating a position of label $i$ by $im$ gives an injection into equal sums at width $(r+1)m$. This proves (1).

For (2) take $2h$ independent uniform positions on $[0,b)$, regarded as an unsigned list $V$. Let $C(V)$ count signings with $h$ positive signs and zero sum. Then $\mathbb E C=\binom{2h}h M(b,h)$. Give $V$ weight proportional to $C(V)$, choose uniformly one such signing and separate its two sides, preserving order. The output is a uniform returning pair on this shorter interval, since each ordered pair arises from the same number of interleavings. Flipping the signs of all red slots corresponds bijectively to another balanced zero signing precisely for the colourings counted by $T$. Hence $T=C(V)$ and

~~~math
      \mathbb E_{\mathrm{return},b}T^r
                   =\frac{\mathbb E C^{r+1}}{\mathbb E C}
                   \ge(\mathbb E C)^r .
~~~

Inside the return at width $m$ the event of using only the first $b$ positions has probability $A(b,h)/A(m,h)$. This proves (2). The same weighting also gives for $u>0$

~~~math
          \Pr_{\mathrm{return},b}(T\le u)\le
                      \frac{u}{\binom{2h}h M(b,h)} .                  \tag{3}
~~~

## Exact rates on the sequence forced by failure

Suppose uniform exponential growth fails. Use the [sequence for the doubling test](two-colours-for-an-equal-sum-and-doubling-the-interval.md#a-sequence-with-almost-no-gain-from-doubling) with $n$ the bit length of $p$, $m=\lfloor n/2\rfloor$, and $H$ the log measure of the lifting unit. Thus $H\to0$ and $mH\to\infty$. Take any positive integer lengths satisfying $2h/(mH)\to\lambda>0$ and write

~~~math
        g(v)=
        \begin{cases}
             \ln v-1 & 0\lt v\le1,
             \\ -1/v & v\ge1 .
        \end{cases}
~~~

For either $W=T$ or $`W=T_*`$ and every fixed integer $r\ge1$,

~~~math
     \boxed{\displaystyle
       \frac{\ln\mathbb E W^r}{2h}
           \longrightarrow r\ln2+g(\lambda/(r+1))-g(\lambda).}         \tag{4}
~~~

The right side is a lower bound on the limit inferior for every fixed real $r>0$. It is also the exact limit for real $r>0$ when $\lambda\ge\lceil r\rceil+1$.

In fact the [walk estimates (3) and (6)](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths) give for any fixed $c>0$ and any integer $b\sim cm$,

~~~math
          \frac{\ln M(b,h)}{2h}\longrightarrow g(\lambda/c).
~~~

The same norm comparison applies on each fixed multiple of the interval, since a nonzero reading of a relation with at most $2h$ slots has log absolute norm at most $bH+d\ln(2h)=o(n)$, where $d$ is the degree of the unit. This is below $\ln p$.

For the upper bound insert this limit at $c=r+1$ and $c=1$ in (1). For the lower bound take $c=\min(1,\lambda/(r+1))$ in (2), using $b=m$ if $c=1$. The resulting lower limit is

~~~math
          r\ln2+\ln c+(r+1)g(\lambda/c)-g(\lambda).
~~~

Since $\ln c+(r+1)g(\lambda/c)=g(\lambda/(r+1))$, this proves the claim. For $\lambda\ge\lceil r\rceil+1$ the right hand side of (4) is linear in $r$ from zero through $\lceil r\rceil$, so Hölder interpolation between integer moments proves the matching upper bound.

## Typical counts and rare counts

For $\lambda\ge2$ the two random variables $\ln W/(2h)$ both converge in probability to $\ln2-1/\lambda$. At each fixed distance $\epsilon>0$ the exceptional probability is at most $\exp(-2h\epsilon+o(h))$. This follows from (3) with $b=m$ for the lower tail and (4) at $r=1$ for the upper tail. The same result applies at any width $b\sim cm$ with $\lambda/c\ge2$, using $\lambda/c$ in the formula.

At the factorial crossing on the shorter interval, $\lambda=1$. For this case (4) gives

~~~math
             \frac{\ln\mathbb E W^r}{2h}
                   \longrightarrow r\ln2-\ln(r+1)
                   \qquad(r=1,2,\ldots).                            \tag{5}
~~~

In particular $\mathbb E W=e^{o(h)}$ and $\mathbb E W^2=(4/3)^{2h+o(h)}$. All real powers in $[0,1]$ have log mean $o(h)$ since $1\le W^r\le W$ there.

Here is an exact tail estimate explaining the higher moments. For each integer $k\ge2$, put $t_k=\ln2-1/k$. Then

~~~math
   \boxed{\displaystyle
       \lim\frac{1}{2h}\ln\Pr\left(\frac{\ln W}{2h}\ge t_k\right)
                             =1-\frac1k-\ln k .}                      \tag{6}
~~~

Markov's inequality with $r=k-1$ in (5) proves the upper bound. For the lower bound fix $0<c<1/k$ and require that all positions lie in the first $\lfloor cm\rfloor$ sites. This has log probability divided by $2h$ tending to $\ln c+1-c$. Conditional on it, $\ln W/(2h)$ tends to $\ln2-c>t_k$ by the typical count estimate above. Let $c$ increase to $1/k$ to obtain (6).

More generally, for $0<c\le1/2$ and $t=\ln2-c$, the same argument gives

~~~math
 \begin{aligned}
    1-c+\ln c
       &\le\liminf\frac1{2h}\ln\Pr(W\ge e^{2ht})
       \\ &\le\limsup\frac1{2h}\ln\Pr(W\ge e^{2ht})
               \le\min_{r=1,2,\ldots}\big(rc-\ln(r+1)\big).
 \end{aligned}
~~~

The continuous minimum over real $r\ge1$ equals the left side. A matching upper bound at real moments in (5) would therefore fill the intervals between successive $t_k$.

## A single upper tail that would suffice

Take $m=\lfloor n/2\rfloor$ and choose $h$ by the [first factorial test at this width](two-colours-for-an-equal-sum-and-doubling-the-interval.md#a-sequence-with-almost-no-gain-from-doubling). Fix any $k\ge2$ integral. To prove uniform exponential growth, it suffices to find constants $\delta,\epsilon>0$ such that whenever $p$ is sufficiently large, $x$ has order at least $n$ and $h\le\delta m$,

~~~math
     \Pr\left(T_*\ge(2e^{-1/k})^{2h}\right)
             \ge \exp\left(2h\left(1-\frac1k-\ln k+\epsilon\right)\right).
~~~

Indeed the failure sequence has $h/m\to0$ and violates this by (6). Necessity follows because under uniform growth the [exponential tail for the walk](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) forces $h\gg m$ as in the [factorial test](a-single-endpoint-count-at-the-factorial-crossing.md#why-this-particular-crossing). The shorter interval has exponential growth too by decomposing the original list into two translates and at most one extra site. Equivalently the tail estimate there follows directly from the dissociated-set bound on this interval.

At $k=2$ the displayed threshold is $(4/e)^h$ colourings. The exponential cost in (6) is attained by confining the returning pair to about half the positions. The missing gain must improve the exponential rate supplied by this construction.

## Colour patterns at individual positions

For fixed integer $r\ge2$, bias the uniform returning pair by $W^r$, then choose $r$ independent uniform colourings counted by $W$. Equivalently, draw uniformly a pair together with $r$ such colourings. Write $I_j$ for the position in slot $j$ and $`s_j\in\{0,1\}^r`$ for the red indicators across those colourings. On the same sequence as in (4), for **any** prescribed functions

~~~math
         f_j:[0,m)\times\{0,1\}^r\to[-1,1],\qquad
         \sum_s f_j(i,s)=0\quad\text{for each }i,j,
~~~

and fixed $\epsilon>0$, the biased experiment satisfies

~~~math
      \boxed{\displaystyle
      \Pr\left(\left|\sum_{j=1}^{2h} f_j(I_j,s_j)\right|
                              \ge 2h\epsilon\right)
               \le e^{-c_{\epsilon,r} h}.}                            \tag{7}
~~~

The functions may depend on the input, including the multiplier. In particular every pattern occurs in a fraction $2^{-r}+o(1)$ of slots in probability. Within any prescribed set of positions the number of occurrences differs from $2^{-r}$ times the number of slots falling there by $o(h)$ in probability.

Here is a finite bound behind (7). Let $L=2^r$, $k=r+1$, and let $w_i(s)\ge0$ have mean one on the cube for each position $i$. Write $e_p(z)=\exp(2\pi\mathrm i z/p)$. There is an $\eta_r>0$ such that whenever $|w_i(s)-1|\le\eta_r$ throughout,

~~~math
    \mathbb E_\xi \left|
       \sum_{i\lt m}\sum_s w_i(s)e_p((\xi_0+s\cdot\xi)x^i)
                          \right|^{2h}
       \le (h+1)(L/k)^{2h}A(km,h).                                    \tag{8}
~~~

To prove this, identify a vertex $s$ with the column $(1,s)$. For each edge $`\{u,v\}`$ of the cube we can choose $r$ common columns such that adjoining either endpoint gives a basis of determinant $\pm1$. Indeed for $u=0$, $v=e_1$, take the vertices $e_2,e_1+e_2,e_3,\ldots,e_r$. The two bases are related by $v=u+(e_1+e_2)-e_2$ in column notation. Coordinate permutations and flips give every edge and preserve unimodularity.

Choose a random coordinate permutation and flips to transport the example, giving a random edge and two possible bases. For every site $i$ choose one of those bases. The choices can be arbitrary, with the same edge used for all sites. For this system the unweighted sum over the $k$ selected vertices at each site, after a change to independent frequencies $z_0,\ldots,z_r$ using the first basis, has the form

~~~math
              D+U,\qquad D=\sum_{a=1}^r F(z_a),\quad
              U=\sum_{i\lt m}\gamma_i e_p(z_0x^i),\qquad |\gamma_i|=1 .
~~~

The $\gamma_i$ depend only on $z_1,\ldots,z_r$ and the choices. Conditional on these variables, $\mathbb E_{z_0}|U|^{2a}\le A(m,a)$ by expanding and taking absolute values on the returning terms. Apply Cauchy–Schwarz to the $h+1$ terms of the binomial expansion of $(D+U)^h$ to get

~~~math
 \begin{aligned}
    \mathbb E|D+U|^{2h}
        &\le(h+1)\sum_{a=0}^h\binom ha^2
                           \mathbb E|D|^{2(h-a)} A(m,a)
        \\ &\le(h+1)\mathbb E|D+F(z_0)|^{2h}
         \le(h+1)A(km,h).
 \end{aligned}
~~~

The penultimate inequality retains the equal-index terms in the squared binomial expansion. The omitted terms have nonnegative expectations since they count assignments. The last inequality is the injection from (1).

With fair choices of endpoints, the expected indicator of a vertex at each site equals $k/L$ by symmetry. Adjust the choice probabilities at each site to make this expectation $(k/L)w_i(s)$. To see this, use a spanning tree of the cube. On an edge, changing the choice probability by $b$ transfers $b/E$ between the endpoints in the expected indicator, where $E=rL/2$ is the number of edges. The desired changes have sum zero. Orient the tree away from a root and send across each tree edge the sum of desired changes in the subtree below it. Each flow has magnitude at most $k\eta_r$, so taking $\eta_r\le1/(2Ek)$ keeps all probabilities valid. This works with the same random edge for all sites, since the choice given the edge may depend on the site. Jensen applied to the resulting mixture proves (8).

For (7) first allow all colourings counted by $`T_*`$. Weight the assignments by $\exp(t\sum_j f_j(I_j,s_j))$. For each slot the mean of $e^{t f_j(i,s)}$ over $s$ is at most $\exp(C t^2)$ for $|t|\le1$ by the zero mean and Taylor's formula. Dividing by that mean gives weights satisfying the hypotheses of (8) for all sufficiently small $|t|$ depending only on $r$. The division is done in the nonnegative assignment count, costing at most $e^{2hCt^2}$. The normalized sum is a Fourier expectation of $2h$ factors of the form in (8) or their conjugates. Apply Hölder with every exponent $2h$. Even if we seek only the colourings counted by $T$, this bounds the weighted count from above, so in either biased experiment

~~~math
      \mathbb E_{\mathrm{biased}}\exp\left(t\sum_j f_j(I_j,s_j)\right)
         \le e^{2hCt^2}
           \frac{(h+1)(L/k)^{2h} A(km,h)}
                {A(m,h)\mathbb E W^r}.
~~~

The fraction is $e^{o(h)}$ by (4) and its proof. Exponential Markov bounds at a sufficiently small fixed $t$ of each sign prove (7).

The restriction $r\ge2$ is essential. At the factorial crossing with $r=1$, for any fixed $0<a<1$ and $i/h\to a$, the probability in the biased experiment that both sides have exactly $i$ red slots is

~~~math
         \binom hi^2\frac{A(m,i)A(m,h-i)}{A(m,h)\mathbb E W}
                          = e^{o(h)} .
~~~

Indeed use $g(a)=\ln a-1$, $g(1-a)=\ln(1-a)-1$ in the walk estimate, use (5) at $r=1$ and apply Stirling's formula. Thus even a fixed deviation from the fair fraction can have subexponential cost for one colouring.

## Exact distance distribution on the exponential scale

At $\lambda=1$, choose a returning pair with bias $W^2$ and then two independent uniform colourings counted by $W$. Put $N=2h$ and let $D$ count the slots on which they disagree. For every fixed $y>0$,

~~~math
     \boxed{\displaystyle
        \left(\mathbb E_{\mathrm{biased}} y^D\right)^{1/N}
             \longrightarrow
                 \max\left(\frac34,\frac{1+y}2,\frac{3y}4\right).}     \tag{9}
~~~

For every sequence of even distances $2i$ with $0\le i\le h$ and $i/h\to a$,

~~~math
       \frac1N\ln\Pr_{\mathrm{biased}}(D=2i)\longrightarrow
             J(a)=
       \begin{cases}
             \ln(3/4)+a\ln2 & 0\le a\le1/3,
             \\ \mathcal H(a)-\ln2 & 1/3\le a\le2/3,
             \\ \ln(3/4)+(1-a)\ln2 & 2/3\le a\le1 ,
       \end{cases}                                                    \tag{10}
~~~

where $\mathcal H(a)=-a\ln a-(1-a)\ln(1-a)$ with $0\ln0=0$. In particular the middle third has the same exponential rates as the distance between two independent fair binary words. Near the ends of the range the probability is exponentially larger.

For (9), consider $1/2\le y\le1$. In the Fourier formula for $r=2$ the four weights of the vertices are $1,y,y,1$ in the order $00,01,10,11$. Every triple is a basis. The normalized weights are each at most $1/3$, so they are a mixture of uniform probabilities on triples. Indeed omit each vertex with probability one minus three times its normalized weight. As for (1), Jensen bounds the weighted count for either $W$ by $(2(1+y)/3)^N A(3m,h)$. Divide by $A(m,h)\mathbb E W^2$ and use (5), with $A(3m,h)/A(m,h)=e^{o(N)}$.

For the lower bound the matrix with entries $y^{d(u,v)}$, indexed by binary masks with Hamming distance $d$, is the $N$-fold tensor product of the two by two matrix with diagonal one and off-diagonal entries $y$. For $0<y\le1$ this is positive semidefinite. The constant eigenvector has eigenvalue $(1+y)^N$. Hence for any probability on masks, two independent samples satisfy $\mathbb E y^{d(u,v)}\ge((1+y)/2)^N$. Apply this conditional on the pair. Also $\Pr_{\mathrm{biased}}(D=0)=\mathbb E W/\mathbb E W^2=(3/4)^{N+o(N)}$. These lower bounds and monotonicity up to $y=1/2$ prove (9) for $y\le1$. Complement one colouring to pass from $y$ to $1/y$.

For (10), bounding each term by the whole generating sum and minimizing over $y$ gives the upper bound. At $1/3<a<2/3$ the minimizer is $y=a/(1-a)$. Under the further tilt by $y^D$, the fraction $D/N$ tends in probability to $a$. Indeed (9) near this $y$ has log derivative $a$ with respect to $\ln y$, so the exponential Markov bounds at $ye^{\pm v}$ with $v>0$ sufficiently small give exponential decay outside any fixed neighbourhood. Undoing the tilt gives distances approaching $a$ with log probability divided by $N$ tending to $J(a)$, since there are only $N+1$ possibilities. For $W=T$ these distances are even by the equal red lengths. For $`W=T_*`$ use the same lower count from $T$, since the two normalizations agree to exponential order. Thus there exist even distances with this limit, also at $a=1/3,2/3$ by approaching them from the interior and taking a diagonal sequence. The two endpoints $0,1$ are attained by identical and complementary colourings.

To obtain every prescribed even distance we use concatenation. All the preceding rate statements at $\lambda=1$ apply also in blocks of positive limiting relative width with lengths in the same proportions. For fixed $0<b<1$ take $h_1\sim bh$, $m_1\sim bm$, $h_2=h-h_1$ and $m_2=m-m_1$. Place any two returning pairs with their two colourings on the consecutive blocks, interleaving the lists on each side arbitrarily. Their distances add. Interleavings and constituent data can be recovered from the output positions. The ratio of the product of the two biased counts, including both interleaving factors, to the biased count on the full interval is

~~~math
        \binom h{h_1}^{\!2}
          \frac{\prod_{\ell=1,2}
                 \left(A(m_\ell,h_\ell)\mathbb E_\ell W^2\right)}
               {A(m,h)\mathbb E W^2}
                    = e^{o(N)} .
~~~

Here $\mathbb E_\ell$ is the ordinary returning-pair expectation in that block. The binomial factors cancel the powers of relative widths by Stirling, and the normalized walk and second moment rates agree at all three widths. Thus interpolating between $0$ and $1/3$ or between $2/3$ and $1$ by concatenating proves existence of even distances with the claimed rate on all the linear parts of $J$.

Finally every prescribed even distance $2i$ has a crude lower rate at least $\ln(3/4)$. Take one colouring constant blue and the other with $i$ red slots per side. The count divided by $A(m,h)$ is $e^{o(N)}$ by the calculation after (8). This also holds for $i/h\to0$ or $1$, since if $i=o(h)$ then $\ln M(m,i)=o(h)$ by monotonicity and the walk limit at an arbitrarily small fixed positive proportion of $h$. For $0<a<1$, reserve a block of relative size $\delta>0$. Use the just-proved existence result at fraction $a$ on the first block. The remaining distance is even, lies in the permitted range on the reserved block for large inputs and has the crude lower rate there. Concatenation gives a lower rate at least $(1-\delta)J(a)+\delta\ln(3/4)$. Letting $\delta$ decrease to zero completes (10).
