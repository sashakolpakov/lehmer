# A single scale for all shifted sums in a prime cycle

## A finite inequality independent of the choice of digit set

Let $T$ be a symmetric subset of a finite abelian group containing zero, and let $x$ act by an automorphism. Use $bT$ for the sum of $b$ copies and write

~~~math
        W_b(l)=\bigcap_{i=0}^l x^{-i}(bT),
                   \qquad X_r Z=\bigcup_{i=0}^r x^i Z.
~~~

Fix integers $n,q\ge1$. At each $0\le l\le n$ set

~~~math
    M_l=\ln\max_{b\ge1}\frac{|W_b(l)|}{b^q}.
~~~

Only positive integers $b$ with $b^q$ at most the order of the group need be tested, since $b=1$ gives at least one. At $l=n$ choose **one** maximizing integer $b_0$ and put $Z=W_{b_0}(n)$.

**Lemma.** For every $0\le r\le n$ and integer $B\ge1$,

~~~math
   \boxed{\displaystyle
       \ln\frac{|B(X_r Z)|}{|Z|}
           \le \frac rn(M_0-M_n)+q\ln(4B).}                         \tag{1}
~~~

In particular the scale is selected before choosing the number of summands or their shifts. This works for an arbitrary finite group with commutative addition.

For $0\le j-a\le j+a\le n$, consider $(u,v)\mapsto u+x^a v$ on $W_b(j)^2$. Each image belongs to $W_{2b}(j-a)$. Subtract a fixed representation from all representations of that image. The second differences determine the first and belong to $W_{2b}(j+a)$, since their visits from $0$ to $j$ and from $a$ to $j+a$ cover the whole interval. Consequently

~~~math
              |W_b(j)|^2\le |W_{2b}(j-a)|\,|W_{2b}(j+a)|.
~~~

Divide by $b^{2q}$, use the maximum at $j$, and take logs. This gives

~~~math
                    2M_j\le M_{j-a}+M_{j+a}+2q\ln2 .
~~~

Subtract the chord joining $M_0$ and $M_n$. At a maximum of the excess, take $a=\min(j,n-j)$. One excess on the right is zero and the other is at most the maximum. Thus every excess is at most $2q\ln2$. Finally $B(X_r Z)\subseteq W_{Bb_0}(n-r)$, so

~~~math
     \ln |B(X_r Z)|\le M_{n-r}+q\ln(Bb_0),
                   \qquad \ln|Z|=M_n+q\ln b_0 .
~~~

Subtract and apply the chord bound. This proves (1).

## A test at arbitrarily large widths with ordinary modular visits

Use the [finite matrix experiment](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at width $n$. It supplies the selected prime, multiplier $x$, digit set $T=T_n$ and codimension $D$ of the row lattice. Let

~~~math
  W=W_1(n),\qquad v=\ln|T|/n,\qquad q=4D .
~~~

Use the maximizing set $Z$ of the lemma with this $q$. Every visit of a residue in $Z$ is tested separately, solely by membership in $b_0 T$. Put

~~~math
      S=\ln|Z|,\qquad r_Z=\lceil\log_2|Z|\rceil,\qquad
               \gamma_Z=\frac1S\ln\frac{|Z+x^{r_Z}Z|}{|Z|}.
~~~

**Theorem.** Uniform positive exponential growth of the ordinary binary subset sums is equivalent to having some $c>0$ with

~~~math
           \boxed{\displaystyle
            |Z+x^{r_Z}Z|\ge |Z|^{1+c v^{1/3}}}                      \tag{2}
~~~

at **arbitrarily large widths**, even if we can choose the ties at those widths. If the gap fails, then at **every** sufficiently large width, uniformly over all choices,

~~~math
      \gamma_Z\ll v^{1/3}/\ln(1/v).                                   \tag{3}
~~~

If the gap holds, $\liminf\gamma_Z>0$. This gives the same pointwise test as for the [compatible subset](one-shift-determined-by-the-size-of-the-set.md#what-the-abel-estimate-saves), with no compatibility test. The price is one optimization of a ratio of ordinary cardinalities. We do not prove (2).

## How far the scale can move

Use $G$ for the minimizing polynomial, $P$ for its irreducible factor vanishing at $x$, $d=\deg P$ and

~~~math
     t=t_n,\qquad h=\ln M(G),\quad H=\ln M(P),\quad
     Y=n(t-h),\quad Y_P=n(t-H),\quad \Lambda=\ln(n/D).
~~~

Here $t$ is the minimum log volume per fitting shift. In particular $D=\deg G$, $D=o(n)$, $v=t+O(D/n)$ and $t<0.17$ eventually. Write $S_W=\ln|W|$.

We need the leading coefficient of $\ln b$ in two upper bounds. The [projected ball count](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates) gives

~~~math
 \begin{aligned}
         \ln |bT|&\le nt+D\ln b+O(D),
         \\ \ln|W_b(n)|&\le Y_P+2D\ln b+O(D).
 \end{aligned} \tag{4}
~~~

Indeed the ball of projected representatives enlarged by a cell has radius at most $C b\sqrt D$, so its volume is at most $(C' b)^D$. For the second inequality use the [two-visit injection (4)](one-shift-determined-by-the-size-of-the-set.md#a-bound-for-the-original-visits) at $l=n$. Each of the two coordinates has one such ball bound, and the word classes used in the injection contribute at least $nt+nH$ in log size.

It follows that $M_0=nt+O(D)$ and

~~~math
 \begin{aligned}
            S_W&\le M_n=S-4D\ln b_0,
            \\ 2D\ln b_0&\le Y_P-S_W+O(D),
            \\ S_W&\le S\le 2Y_P-S_W+O(D).
 \end{aligned} \tag{5}
~~~

In particular $r_Z\le n$ eventually since $2t<\ln2$. Also $b_0\le e^{n/8}$ eventually. By [the lower count from a cut relation](a-convex-body-for-every-shift-at-every-width.md#the-lower-bound-from-cutting-one-relation),

~~~math
               S_W\ge Y-O(D+Y/\Lambda).
~~~

Hence (1) gives the following estimate simultaneously for all shifts and summand counts,

~~~math
       \boxed{\displaystyle
       \ln\frac{|B(X_r Z)|}{|Z|}
         \le rh+O\left(D\ln(2B)+\frac{rY}{n\Lambda}\right).}          \tag{6}
~~~

In particular, if $t\to0$, the [cube root bound](a-cube-root-bound-for-the-degree-of-a-near-minimizer.md#a-bound-with-the-actual-error-in-the-minimum) gives $D\ln(1/t)\ll t^{1/3}Y$, so $S\ge(1-o(1))Y$, $v\sim t$ and $\gamma_Z\ll t+D/S$. This proves (3).

## The converse and a two-sided estimate

Suppose first $G=PC$ with $C$ cyclotomic or constant. Then $h=H$ and $Y_P=Y$. From (5) and [the cost of discarded dimensions (7)–(8)](one-shift-determined-by-the-size-of-the-set.md#the-cost-of-discarded-dimensions),

~~~math
  Y\ll S_W,\quad D=d+O(S_W/\Lambda),\quad
  S,\ S_W,\ \ln |A|=Y+O(d+Y/\Lambda).                               \tag{7}
~~~

The last estimate holds separately for all three sizes, where $A$ is the compatible subset of $W$.

We have $\gamma_Z\gg d/S$. Indeed $Z$ contains $W$ and lifts to the power order of $P$ via words with digits of magnitude at most $63 b_0$. All equalities of sums of at most three elements lift, by the [norm test](covering-the-orbit-body-by-rounding-one-relation.md#complete-residue-systems-inside-the-actual-set) since $3b_0\le e^{n/4}$. The complete residue system for $W$ modulo two therefore gives $|3Z|\ge2^d|Z|$ by translating the scalar double of the lifted set by representatives of the $2^d$ classes. The [three-sum inequality (3)](one-shift-determined-by-the-size-of-the-set.md#a-lower-bound-from-addition-alone) proves the claim.

As in [the two-copy comparison (8)–(9)](one-shift-determined-by-the-size-of-the-set.md#when-there-is-a-single-noncyclotomic-factor), inclusion of $A$ in $Z$ gives

~~~math
              \ln|Z+x^{r_Z}Z|\ge 2\ln |A|-(Y-r_ZH)_+-O(D).
~~~

Using (7), $H<\ln2$ and the preceding lower bound from addition gives $H\ll\gamma_Z+1/\Lambda$. If the binary gap is positive, eventually every minimizing $G$ has $G=PC$ as each noncyclotomic factor would cost at least the limiting minimum and $t$ tends to that minimum. Then $H$ is bounded below and $1/\Lambda\to0$. This proves the positive direction in (2).

When $G=PC$ and $t$ is sufficiently small one has the stronger lower bound

~~~math
                 \gamma_Z\gg H+d/S .
~~~

To see this take the [reciprocal pair bound (1)](reciprocal-symmetry-for-two-lifts-at-any-separation.md#two-norms-for-an-arbitrary-separation) with $L=0$, multiplier $\alpha^{n+l}$ for a root $\alpha$ of $P$, and norm cutoff $40000 b_0\sqrt D$. As in the [application to the original visits](reciprocal-symmetry-for-two-lifts-at-any-separation.md#from-pair-counts-to-expansion), it bounds the log multiplicity of sums of two lifted elements at separation $l$ by

~~~math
                  (Y-lH)_++O(D\ln(2b_0)).
~~~

The identifications of the lifts at times zero and $n$ still hold by $3b_0\le e^{n/4}$. By (5), $D\ln(2b_0)\ll D+Y/\Lambda=o(Y)$ as $t\to0$, and $S\sim Y$. Take $l=m r_Z$ with $m=\lceil Y/(r_Z H)\rceil$. The log gain there is at least $S-o(S)$, entirely in the power order. The sumset triangle inequality on successive dilates gives at least $(S-o(S))/m$ at separation $r_Z$. This sum lifts exactly from the prime cycle, and $r_Z H/Y=o(1)$, proving the lower bound. In particular at these widths

~~~math
            H+d/S\ll\gamma_Z\ll H+D/S+Y/(n\Lambda).
~~~

This estimate allows $H$ and the dimension per unit of log size to tend to zero simultaneously. It does not establish (2).
