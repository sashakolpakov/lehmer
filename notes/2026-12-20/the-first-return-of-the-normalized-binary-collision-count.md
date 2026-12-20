# The first return of the normalized binary collision count

All the data in this test come from ordinary subsets in one prime cycle. The inequality only asks for a return to an earlier level. Equality suffices.

## The finite question

Take an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. For $1\le j\le n$ put

~~~math
 C_j=4^{-j}\#\left\{(U,V):U,V\subseteq[0,j),
                  \ \sum_{i\in U}x^i=\sum_{i\in V}x^i\bmod p\right\},
 \qquad
 b=\max\{k\in\mathbb Z_{\ge1}:C_n^k\ge2^{-n}\}.
~~~

Here the intervals consist of integers. We have $2^{-n}\le C_n\lt1$. Call a prefix of length $i$ injective if $C_i=2^{-i}$, so its subset sums are all different.

**Question.** Is there an integer $b_0\ge2$ such that at every sufficiently large input with $b\ge b_0$, for every injective prefix $i$, some integer $j$ satisfies

~~~math
      \boxed{\displaystyle
        i\lt j\le\min(n,4^b i),\qquad
                     C_j^n\ge C_i^n C_n^{j-i}\ ?}                    \tag{1}
~~~

This is equivalent to uniform exponential growth. We can restrict the question to an unbounded set of bit lengths. All comparisons in (1) are rational. The reference value is attained or exceeded by $j=n$ whenever $i\lt n$, because $C_n^i\ge2^{-in}$. Thus the issue is **how long one must wait** when $4^b i\lt n$.

We can even restrict to one prefix chosen before the binary counts. Find the first length $l$ for which the sums of the first $l$ powers with coefficients from $0$ through $2^{l+1}$ are not all distinct. Use $i=l-1$. For large $n$ this is positive and $l\le\lceil\sqrt n\rceil$ by pigeonhole. This choice is optional.

## A weighted version

Write $s=-(\ln C_n)/n$ and $K_j=-\ln C_j$. Condition (1) asks that $K_j-js$ return to or below $K_i-is$. The equivalent weighted question allows, for each $i$, any real mean length $1\le m\le 4^b i-i$. Take $N$ geometric on the positive integers with mean $m$, a point mass at one for $m=1$, and set $J=\min(n,i+N)$. Ask for

~~~math
              \mathbb E[K_J-Js]\le K_i-is .                           \tag{2}
~~~

This is a finite sum since the geometric tail is put at $n$. The equivalence proved here is between the uniform assertions, without asserting either implication at a single input.

## Why the two tests suffice

If the number of distinct ordinary sums grows uniformly exponentially, a positive fraction of the sites have distinct subset sums by the [shattering bound](how-any-fixed-excess-of-unused-marks-forces-exponential-growth.md#a-converse-for-arbitrary-families-of-lists). Conditioning on all other bits, each atom is at most two to the negative of the number of selected sites. Therefore $s$ is bounded below, $b=\lfloor\ln2/s\rfloor$ is bounded above, and we can choose $b_0$ larger. The substantive direction is to force a long delay under failure.

Suppose growth fails. Use the [slow choice of reductions](an-exponentially-small-excess-at-one-prescribed-size.md#choosing-the-reductions-slowly-enough) at every sufficiently large bit length. Write $d$ for the degree of the chosen unit $\beta$ and $H=\ln M(\beta)\to0$. We may also require $d^2=o(n)$ by increasing each starting length. All binary equalities at lengths through $n$ are preserved. The optional rule for $i$ selects exactly $d$. Indeed the monic minimal polynomial has coefficients of magnitude at most $2^d e^H$, by the elementary symmetric functions, and gives a difference of allowed words at length $d+1$. At lengths through $d$ a nonzero difference is nonzero at $\beta$ by degree. Its absolute norm is at most $(d2^{d+1})^d e^{dH}\lt p$, precluding a new equality. In particular $i=d$ is an injective prefix.

For the rest of the proof work on the powers of $\beta$ itself. By [the truncated Gaussian bound for binary collisions](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#ordinary-powers-and-their-largest-fiber), with the successive volume increments $r_a$ starting at $a=1$,

~~~math
    K_j\ge\sum_{a\le j}\Phi_{\pi^2}(r_a),\qquad
    r_a\ge H,\qquad
    \epsilon=H-\Phi_{\pi^2}(H)\ll\sqrt H\,e^{-\pi^2/(8H)} .
~~~

Consequently $s\ge H-\epsilon$, while the embedding bound and slow choice give $s\le H+o(\epsilon)$. Here $\epsilon\asymp\sqrt H e^{-\pi^2/(8H)}$ by the [integral for the truncation error](a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs). Thus $b\to\infty$ and

~~~math
         4^b\epsilon=o(1),
           \qquad 2(\ln2)^2\lt\pi^2/8.                               \tag{3}
~~~

In detail, $C_n^k\ge2^{-n}$ means $ks\le\ln2$, hence $b=\lfloor\ln2/s\rfloor$ and $\ln(4^b)\le2(\ln2)^2/s$. This proves (3) since $1/s=1/H+o(1)$.

## The whole interval after the injective prefix

For $1\le v\le d$, in the power basis the first $d$ columns are the identity and the next $v$ form an integer matrix $M$ of rank $v$. Indeed multiplication by $\beta^d$ is invertible. For an integer $a$ put $w(0)=1$, $w(\pm1)=1/2$ and $w(a)=0$ otherwise. Write $w$ also for the product on integer vectors. The difference of two independent uniform binary vectors of length $v$ has mass $2^{-v}w(y)$ at $y$. Thus

~~~math
 \begin{aligned}
        C_{d+v}
          &=2^{-d-v}\sum_{y\in\mathbb Z^v} w(y)w(My)
          \le 2^{-d-v}\sum_y w(y)w(M' y)
          \le 2^{-d}(3/4)^v ,
 \end{aligned}
~~~

where $M'$ is an invertible selection of $v$ rows. The first inequality drops factors at most one. For the last use Cauchy–Schwarz, injectivity of $M'$ and $\sum_y w(y)^2=(3/2)^v$. We have proved

~~~math
         K_{d+v}-K_d\ge v\ln(4/3) \qquad(1\le v\le d).                \tag{4}
~~~

For larger $v$, $K_{d+v}$ is nondecreasing by contraction under convolution. Thus as far as $j=d+v\le d/\sqrt H$ the gain in (4) with $v=d$ more than pays for $vs\ll d\sqrt H$ when $v\ge d$.

For $j\ge d/\sqrt H$ we use the [reflected root estimate (7)](the-first-block-and-an-abel-test-for-the-excess-of-unused-marks.md#the-additional-cost-of-roots-close-to-the-circle). Since the sum of absolute log moduli is $2H$, at least $d/2$ conjugates have absolute log modulus at most $4H/d$. For $d\lt a\le d/\sqrt H$ these values are at most $1/(16a)$ eventually. Hence $r_a-H\gg d/a$. As $\Phi_{\pi^2}$ is increasing with derivative tending to one at zero,

~~~math
 \sum_{a\le j}\big(\Phi_{\pi^2}(r_a)-\Phi_{\pi^2}(H)\big)
                  \gg\sum_{d\lt a\le d/\sqrt H} d/a
                  \gg d\ln(1/H).
~~~

Using $K_d=d\ln2$ and $s-\Phi_{\pi^2}(H)\le2\epsilon$, we conclude from all three ranges, for some absolute $c>0$ and **all** $1\le v\le n-d$,

~~~math
  \boxed{\displaystyle
     K_{d+v}-K_d-vs\ \ge\ c\min(v,d)-4\epsilon v .}                   \tag{5}
~~~

Indeed in the last range $j\le2v$, and $d\ln(1/H)$ absorbs $K_d$. By (3) the right side is strictly positive for $v\le 4^b d$. Thus no return in (1) is possible at $i=d$.

For (2) take $v=\min(N,n-d)$. Since $n\ge2d$ eventually,

~~~math
   \mathbb E\min(v,d)=m(1-(1-1/m)^d)\gg\min(m,d),
                       \qquad \mathbb E v\le m .
~~~

Now $4\epsilon m=o(\min(m,d))$ uniformly for $1\le m\le4^b d$ by (3). Averaging (5) proves failure of (2) throughout the requested range. This completes both equivalences.
