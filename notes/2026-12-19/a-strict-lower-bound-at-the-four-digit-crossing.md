# A strict lower bound at the four-digit crossing

The initial dilates force a positive contribution to the Abel mean. Two ingredients make the constant explicit. A small fraction of the bits can supply both a lattice cube and a bound on the largest residue class. The middle of the Abel sum can then be bounded from below **after both ends have been removed**.

## The bound

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Write $B$ for the set of binary sums of the first $n=2^j$ powers of the selected multiplier $y$ at the original $n$-bit prime $p$. Use natural logs and set

~~~math
 S=\ln|B|,\qquad Q=2S-\ln|B+y^n\cdot B|,\qquad
 \rho=S/n,\qquad T=\ln(1/\rho).
~~~

A dot denotes scalar multiplication. Write $bB$ for a sum of $b$ copies of $B$. Define

~~~math
 \begin{aligned}
 f(k)&=\ln|B+2^k\cdot B|-S,\qquad
 m=\min\{1\le k\le n:f(k)\ge S/2\},\qquad N=2m,
 \\ g(k)&=f(k)-k f(N)/N,\qquad z=1-1/N,\qquad
 A_N=\frac1N\sum_{k=1}^{N-1}z^{k-1}g(k).
 \end{aligned}
~~~

The [first crossing estimate (11)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits) guarantees that $m$ exists and goes to infinity. On this sequence,

~~~math
 \boxed{\displaystyle
   \liminf\frac{N^2 A_N}{S}
     \ \ge\ \frac{1-e^{-1}}{\ln 2}\sum_{k\ge1}\ln(1+2^{-k})
     \ >\ 0.792 .}                                                   \tag{1}
~~~

In particular, the Ruzsa triangle inequality has a strict average margin at every fixed initial cut. Denote the degree of the lifting unit by $d$. For any fixed $0<\epsilon<1/2$, let $J$ be the integers between $\epsilon N$ and $(1-\epsilon)N$. We will show

~~~math
 \boxed{\displaystyle
 \frac1{|J|}\sum_{b\in J}\big(f(k)+f(b)-f(k+b)\big)
     \ \ge\ (1-o(1))d\ln(1+2^{-k}) }                                  \tag{2}
~~~

uniformly for positive $k$ with $4^k\rho=o(1)$. The same lower bound holds for $g(k)$ individually.

## Deleting complete bases

First work in $\mathbb Z^d$. Let $B$ consist of the distinct binary sums of $n$ columns, among which $L\ge 1$ disjoint blocks of $d$ columns each form integral bases. Other columns are allowed. Keep $S=\ln|B|$ and put $\eta=S/(Ld)$.

For every $1\le r\le L$ one can delete $r$ complete blocks and obtain a binary sumset $A_r$ with

~~~math
                       \ln|A_r|\ge S-rd\eta .                          \tag{3}
~~~

Indeed take the lexicographically first representative of each element of $B$ and sample one uniformly. The bit vector has entropy $S$. Its restriction to any set of sites is still lexicographically first for its partial sum. A better representation would improve the original one by replacement. Delete $r$ uniformly chosen blocks. For any fixed deletion the entropy on the retained sites is at least the sum over these sites of their original conditional entropies given all earlier bits. This follows by the chain rule and conditioning. Each site is retained with probability at least $1-r/L$. The expected entropy is therefore at least $(1-r/L)S$, and the retained bits are determined by the retained sum. This proves (3).

In particular, work in the basis of a block attaining (3) for $r=1$. Then

~~~math
                       B=A_1+\{0,1\}^d.
~~~

For any positive integer $b$, the sum of $b$ copies of $A_1+[0,1)^d$ lies in $bB+[0,1)^d$. The Brunn–Minkowski inequality for volume gives

~~~math
                      \ln|bB|-S\ge d\ln b-d\eta .                     \tag{4}
~~~

The same argument applied to $C+[0,1)^d$ and $A_1+[0,1)^d$ gives, for every nonempty finite $C\subset\mathbb Z^d$,

~~~math
                |C+B|^{1/d}\ge |C|^{1/d}+|A_1|^{1/d}.                 \tag{5}
~~~

Thus $f(1)\ge d\ln3-d\eta$ immediately, since the digits $0,1,2,3$ give $B+2\cdot B=3B$.

## Expansion in one basis controls every residue class

For every integer $a\ge2$ put $\tau=\eta+(\ln 2)/d$. Then

~~~math
 \boxed{\displaystyle
        \ln|B+a\cdot B|-S
           \ \ge\ d\ln(1+a)-ad\eta-(a-1)\ln 2.}                      \tag{6}
~~~

A large subset of $A_1$ has bounded expansion in the deleted basis. Write $`U=\{0,1\}^d`$ in that basis. There exists $Y\subseteq A_1$ with $|Y|\ge |A_1|/2$ such that

~~~math
                |Y+bU|\le e^{bd\tau}|Y|\qquad(b\ge 1).
~~~

Here is the Petridis argument. Starting with $A_1$, while at least half of $A_1$ remains, remove a nonempty subset $X$ of the remainder minimizing $K=|X+U|/|X|$. Since the sum of the entire remainder with $U$ lies in $B$, we have $K\le2|B|/|A_1|\le e^{d\tau}$. For every nonempty finite $C$ one has

~~~math
                        |X+U+C|\le K|X+C|.
~~~

Indeed order $C$ and expose the translates $X+c$ sequentially. Let $D\subseteq X$ consist of those elements whose translate by the current $c$ was already exposed. Then $D+U+c$ was already exposed in the enlarged sum. The new contribution to the enlarged sum is at most $|X+U|-|D+U|\le K(|X|-|D|)$ by minimality. Sum these inequalities. Induction gives $|X+bU|\le K^b|X|$. Take $Y$ to be the disjoint union of the removed subsets. Summing their bounds proves the claim.

Choose lifts $j$ of the residue classes modulo $a$ and set

~~~math
              C_j=\{(x-j)/a:x\in Y,\ x\equiv j\bmod a\}.
~~~

Translating the points of a single class by $[0,a-1]^d\cap\mathbb Z^d=(a-1)U$ gives disjoint sets. Therefore

~~~math
              a^d|C_j|\le |Y+(a-1)U|
                   \le e^{(a-1)d\tau}|Y|.                             \tag{7}
~~~

This controls the largest class, even for composite $a$. Using (5) on the nonempty classes, followed by (7), gives

~~~math
 \begin{aligned}
    |B+a\cdot B|
       &\ge |Y+a\cdot B|=\sum_j|C_j+B|
       \\ &\ge\sum_{j:C_j\ne\varnothing}
           |C_j|\left(1+(|A_1|/|C_j|)^{1/d}\right)^d
       \\ &\ge\left(|Y|^{1/d}+ae^{-(a-1)\tau}|A_1|^{1/d}\right)^d.
 \end{aligned}
~~~

Since $|Y|^{1/d}\ge e^{-(a-1)\tau}|A_1|^{1/d}$, taking logs and using (3) at $r=1$ proves (6).

## Application to the original prime

Use the [unit lift and norm comparison](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#reading-the-slope-in-the-same-prime-cycle). At the selected near-minima the lift $\beta$ has degree $d$ with $d\ln n=o(S)$ and $n\ln M(\beta)\sim S=o(n)$. All counts for $B+a\cdot B$ with $2\le a\le n$ transfer exactly. A nonzero difference at $\beta$ has absolute norm bounded by

~~~math
                    ((1+a)n)^d M(\beta)^n\lt p
~~~

and thus cannot vanish modulo $p$. Every block of $d$ consecutive columns is an integral basis of $\mathbb Z[\beta]$ since multiplication by $\beta$ is invertible there. Hence we can take $L=\lfloor n/d\rfloor$, so $\eta\sim\rho$.

The [degree bounds](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#a-finite-test) and the selection bounds imply

~~~math
             d\gg Q/\ln n\gg n(\ln j)^3/j^5,\qquad
             \rho\gg j^{-3}.
~~~

In particular $d\rho\to\infty$. By (6), for $2\le a\le n$,

~~~math
             \ln|B+a\cdot B|-S\ge d\ln(1+a)-O(da\rho).                \tag{8}
~~~

The error is $o(d/a)$ when $a^2\rho=o(1)$.

Write $\delta=d+QT\rho^{2/5}$. The [crossing estimate](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits) gives

~~~math
     Nd\ln2=S+O(\delta),\qquad f(N)=S+O(\delta),\qquad
     |g(i)|\ll\delta\quad(1\le i\le N).
~~~

We have $\delta\ll Q\rho^{1/3}/T$. From the [selection bounds](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) we have $Q\ll S/j$ and $\rho\gg j^{-3}$, so $\delta/S\ll\rho^{2/3}/T$. In particular $k=O(T)$ gives $k=o(N)$ and $k\delta/N\ll d\rho^{2/3}$. Taking $a=2^k$ in (8) now gives

~~~math
       g(k)\ge d\ln(1+2^{-k})-O(d2^k\rho+k\delta/N)
                     =(1-o(1))d\ln(1+2^{-k})
~~~

on the stated range. In (2) the average differs from $g(k)$ by the mean of $g(b)-g(b+k)$. Summing cancels all except $k$ terms at either end, for a total error in the mean of $O_\epsilon(k\delta/N)=o(d2^{-k})$. This proves (2).

## Trimming both ends of a subadditive profile

We give the finite principle behind (1). Let $g$ be any real subadditive sequence on $1,\ldots,N$ with $g(N)=0$. Use the same definitions of $z,A_N$ in terms of $g$. For $2\le h\le N/16$,

~~~math
 \boxed{\displaystyle
 (1+O(\sqrt{h/N}))NA_N
       \ \ge\ \sum_{k=1}^{h-1}(z^{k-1}-z^{N-k-1})g(k).}              \tag{9}
~~~

Only subadditivity is needed in the [partial-sum estimates (2) and (3)](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence). They give $A_N\ge0$ and

~~~math
                g(i)\le C N^2 A_N/(i^2-1)\qquad(2\le i\le N).
~~~

Also $g(i)+g(N-i)\ge0$ by subadditivity. Let $P_j=\sum_{i=h}^j g(i)$. Then $P_{N-h}\ge0$ by reflection. Summing $g(k)\le g(i)+g(k-i)$ over $h\le i\le k-h$ gives

~~~math
                   (k-2h+1)g(k)\le2P_{k-h}
                               \qquad(2h\le k\le N).
~~~

Consequently, if $2h-1\le j\le N-h$, the $h$ consecutive numbers $P_{j-h+1},\ldots,P_j$ cannot all be negative. Such a run would force every subsequent $g(k)$ up to $N-h$ to be negative, contradicting $P_{N-h}\ge0$.

Put $\alpha=(h/N)^{1/4}$. When $j\le(1-\alpha)N$, reflection gives $g(i)\ge-C'\alpha^{-2}A_N$ for every $i\le j$. Choose a nonnegative partial sum in the last $h$ places, or start with zero when $j<2h-1$. This gives $P_j\ge-C'h\alpha^{-2}A_N$. When $j>(1-\alpha)N$, use $g(i)\le C''A_N$ after $j$ and $P_{N-h}\ge0$ to get $P_j\ge-C''(N-h-j)A_N$ for $j\le N-h$. Partial summation now gives

~~~math
 \begin{aligned}
   \sum_{i=h}^{N-h}z^{i-1}g(i)
      &=z^{N-h-1}P_{N-h}+\frac1N\sum_{j=h}^{N-h-1}z^{j-1}P_j
      \\ &\ge -O((h\alpha^{-2}+\alpha^2N)A_N)
       =-O(\sqrt{hN}A_N).
 \end{aligned}
~~~

The omitted pairs satisfy $g(N-k)\ge-g(k)$. This proves (9).

For the binary sumset, complementation gives central symmetry up to translation. The [Ruzsa triangle argument](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence) therefore gives subadditivity of $f$ and $g$. Apply (9) at fixed $h$ and insert the individual lower bounds for $g(k)$. We obtain

~~~math
             \liminf\frac{NA_N}{d}
                  \ge (1-e^{-1})\sum_{k=1}^{h-1}\ln(1+2^{-k}).
~~~

Let $h$ tend to infinity and use $Nd\ln2\sim S$ to prove (1).

## Size of the remaining gap

The scale $S/N^2$ can occur for geometric binary supports if the order condition is dropped. For $y=1$ take $n=2^j$ with $j$ even at an $n$-bit prime. Then $B=[0,n]\cap\mathbb Z$. There is no wrap for $1\le k\le j$ once $j$ is large. The intervals in $B+2^k\cdot B$ overlap and

~~~math
        S=\ln(n+1),\qquad f(k)=\ln\left(1+2^k\frac{n}{n+1}\right).
~~~

Thus $m=j/2$, $N=j$ and $f(k)=k\ln 2+\ln(1+2^{-k})+O(1/n)$ uniformly through $N$. Consequently $NA_N\to\sum_{k\ge1}\ln(1+2^{-k})$. This example has order one and does not meet the near-minimum hypotheses.

For the selected sequence, (1) forces a margin of order $d/N$. The [sufficient separation](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#a-single-weighted-inequality-at-the-first-crossing) is $Q\rho^{1/3}/\sqrt T$, while $d\ll Q\rho^{1/3}/T$. The positive margin obtained from the initial dilates alone falls short by a factor of at least order $N\sqrt T$. The uniform exponential bound remains open.
