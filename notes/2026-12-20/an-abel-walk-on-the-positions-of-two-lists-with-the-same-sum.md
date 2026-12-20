# An Abel walk on the positions of two lists with the same sum

There is a test for exponential subset growth with **one list length and one walk determined by the ordinary binary counts**. We prove a lower bound at every prime by inserting a matched pair. If growth fails, the spread at every fixed Abel parameter tends to zero along the same sequence of inputs. Taking the limit in the walk first gives one half along prime bit lengths. Thus the remaining issue is uniformity in the Abel parameter.

## A finite question

Take an odd $n$-bit prime $p$ and $x$ of order at least $n$. Let $m=\lfloor n/2048\rfloor$, and use independent fair signs $X_0,\ldots,X_m$ to calculate

~~~math
     Y=\sum_{i=0}^m (1+X_i)x^i/2,\quad U=\mathbb E[X_0\mid Y],\quad
     a_i=\mathbb E[U X_i],\qquad R=a_0=\mathbb E U^2.
~~~

All are computed from ordinary subsets. We have $0<R\le1$. Indeed $R=0$ would make the suffix sum uniform by invariance under adding one, impossible for $2^m$ words at an odd prime.

On the cycle of $n$ **positions**, take the step law $\nu$ proportional to $a_i^2$ on $1\le i\le h=\lfloor\sqrt n\rfloor$. Assume $n$ large enough that $h\le m$. If all these entries vanish, take the single step one. For $0\le t<1$ use the probability

~~~math
       \mu_t=(1-t)\sum_{s\ge1}t^{s-1}\nu^{*s},
            \qquad \mu_t=(1-t)\nu+t\,\nu*\mu_t .                      \tag{1}
~~~

This is a finite linear system with unique solution by contraction. Thus for rational $t$ the whole test uses rational arithmetic.

Put $j=\lceil nR/8\rceil$, $u=j/n$. Choose uniformly a pair of ordered lists $L,D$ of length $j$ with entries in $[0,n)$, repetitions allowed, subject to

~~~math
                     \sum_s x^{L_s}=\sum_s x^{D_s}\pmod p .
~~~

From the first list form the probability on positions

~~~math
                    P_t(y)=\frac1j\sum_{s=1}^j \mu_t(y-L_s).
~~~

This is a random slot followed by the walk. Let $B(t)$ be the expected sum of the **smallest** $\lfloor n/2\rfloor$ entries of $P_t$. The ordering is made separately for each list. No estimate for an arbitrary family of shift sets is required.

**Theorem.** Uniform exponential growth of the ordinary subset sums on the first $n$ powers is equivalent to

~~~math
 \boxed{\displaystyle
    \text{For some fixed }t<1\text{ in }[0,1)
     \text{ and }c>0,\quad B(t)\ge c
     \text{ at all sufficiently large eligible inputs.}}             \tag{2}
~~~

One may require $t=1-1/k$ for an integer $k\ge2$. It suffices to prove the bound on any unbounded sequence of bit lengths. This uniform lower bound remains open.

An unconditional estimate, valid at every sufficiently large input, is

~~~math
      \boxed{\displaystyle B(t)\ \ge
       \ \frac{1}{4u}\left(\frac{u^2}{128}
                            -(1-t)-t^h\right)_+.}                   \tag{3}
~~~

For example $B(t)\ge u/1024$ whenever $(1-t)+t^h\le u^2/256$. At a fixed input there is a sharper bound in the limit $t\uparrow1$ if the steps generate the whole position cycle. In that case $\mu_t$ tends to uniform by (1) and the Fourier transform, so $B(t)$ tends to $\lfloor n/2\rfloor/n$. We do not need a generation assumption.

## Inserting one matching pair

The key estimate works for **every probability $\mu$ on the cycle** in place of $\mu_t$. Write $\mathbb P_l$ for the conditional law of the two lists at length $l$, $M_l$ for the probability of equal sums before conditioning, and $v=M_{j+1}/M_j\le1$ by convolution with one independent slot. Let $N_i,N_i'$ be the multiplicities of $i$ on the two sides. At a fixed position $y$ write

~~~math
        C_y=\sum_i \mu(y-i)N_i,\qquad
        W_y=\sum_i \mu(y-i)N_i N_i',\qquad
        b=\frac{(j+1)^2}{n^2 v}\ge u^2 .
~~~

On the left below use length $j+1$ and on the right length $j$. For any function $f$,

~~~math
  \mathbb E_{j+1} W_y f(C_y)
      =b\sum_i \mu(y-i)\,\mathbb E_j f(C_y+\mu(y-i)).                 \tag{4}
~~~

Indeed one may designate a slot on each side in $(j+1)^2$ ways. Forcing their common entry to be $i$ costs $1/n^2$ before conditioning. After deletion the sole constraint is the original equality at length $j$. This proves (4).

Average also over uniform $y$. By the same deletion,

~~~math
      \mathbb E_{j+1,y}\sum_i\mu(y-i) N_i (N_i')^2=b(1+u)
~~~

since the extra factor is $1+N_i'$ on the shorter pair, and averaging over $y$ makes the inserted site uniform. Pointwise $W_y^2\le C_y\sum_i \mu(y-i)N_i (N_i')^2$ by Cauchy–Schwarz. Using (4) with the indicator of $`C_y\le e+\|\mu\|_\infty`$ therefore gives, for every $e\ge0$,

~~~math
  b\Pr_{j,y}\{C_y\le e\}
     \le\mathbb E_{j+1,y} W_y\mathbf1_{\{C_y\le e+\|\mu\|_\infty\}}
     \le\sqrt{(e+\|\mu\|_\infty)b(1+u)} .                             \tag{5}
~~~

This avoids a comparison of the two conditional list laws in total variation.

Take $`e=(b/128-\|\mu\|_\infty)_+`$. When this is positive, (5) bounds the expected fraction of positions with $C_y\le e$ by $1/8$ since $u\le1$. Even within the bottom half, at least $n/4$ positions in expectation have $C_y>e$ for large $n$. Dividing by $j$ gives

~~~math
                    B_\mu\ge\frac1{4u}
                          (b/128-\|\mu\|_\infty)_+.                   \tag{6}
~~~

In the first $h$ steps of the walk, the unreduced partial sums increase strictly and lie in $[1,h^2]\subseteq[1,n]$. They have distinct residues modulo $n$. The stopping weights in (1) are at most $1-t$ and the remaining time tail has probability $t^h$. Thus $`\|\mu_t\|_\infty\le(1-t)+t^h`$. This proves (3).

## Necessity of the fixed parameter bound

If uniform growth holds, $R$ is bounded away from zero on all sufficiently large inputs. To see this let $Q$ be the law of the suffix sum on positions $1,\ldots,m$. The distance in total variation to its translate by one is $\mathbb E|U|\le\sqrt R$, by taking the odds of the two first signs. Also

~~~math
    \sum_v\left(Q(v)-\sqrt{Q(v-1)Q(v+1)}\right)_+
                           \le 2\sqrt R .
~~~

Indeed the geometric mean is at least the minimum. Apply the [three-count equivalence](three-neighbouring-counts-of-ordinary-subsets.md#the-inequality-on-a-prime-cycle). Thus $u$ is bounded below as well. Taking a sufficiently large fixed integer $k$ and then taking $n$ large gives (2) by (3) at $t=1-1/k$.

## A single sequence for all fixed parameters

Suppose uniform growth fails. At each sufficiently large $n$ use the [selection of long reductions](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) with the degree cutoff $\lfloor n^{1/4}\rfloor$ in place of $\lfloor\sqrt n\rfloor$. The same argument applies since the cutoff diverges and $d\ln(2d)=o(n)$. In particular $H=\ln M(\beta)\to0$, $d\le n^{1/4}$ and $d\ln(6n)/n$ is smaller than every fixed power of $\rho=1-e^{-2H}$. We also have $d/(h\rho)\to0$ by the same degree lower bound used there.

Use $b_i=\langle u_0,u_i\rangle$ from the contracting projection at $\beta$. For the short word in the present test, extend $a_i$ by zero after $m$. The [first sign predictor](predicting-the-first-binary-digit-to-every-fixed-order.md#the-estimate) and projection onto the orthonormal signs give

~~~math
     R=\rho+O(\rho^3),\qquad \sum_{i\ge0}|a_i-b_i|^2=O(\rho^3).
~~~

For the first formula use $\mathbb E[U\sum_i b_i X_i]=\rho$ since the linear reading is measurable given the sum and the independent tail. Also $\sum b_i^2=\rho$ and $\sum i b_i^2\le d$ by the [projection formula](two-limiting-profiles-for-the-forced-first-power.md#the-contracting-projection). The probability law $b_i^2/\rho$ loses at most $\rho+d/(h\rho)=o(1)$ on dropping zero and the indices above $h$. By Cauchy–Schwarz the change in the squared weights divided by $\rho$ costs $O(\rho)$ in absolute sum. Therefore the step law in (1) has total variation distance $o(1)$ from the reduction modulo $n$ of this probability. This identifies the steps before either ordered list has been sampled.

Now $2j/(nH)\to1/2$. Apply the [localized sets and their translate bound](the-sum-of-a-returning-list-and-a-set-of-positions.md#finding-shifts-before-seeing-either-list) at width $n$, which meets the hypotheses there since $nH=o(\ln p)$ and $d\ln(3n)=o(nH)$. The [localization theorem](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#localization-and-the-common-sum) supplies a random set $A$ of size $(1/2+o(1))n$ chosen from a deterministic family of $\exp(o(j))$ sets. We have

~~~math
      \sum_i \nu(i)\,\mathbb E_j
                    \frac{|A\triangle(A+i)|}{n}=o(1).                \tag{7}
~~~

Indeed this holds with $b_i^2/\rho$ by the translate bound on integer shifts, and reducing positions modulo $n$ only decreases the discrepancy. The total variation comparison proves (7).

For a fixed $s$ the same holds with $`\nu^{*s}`$ in place of $\nu$, by the triangle inequality. Therefore it holds for $\mu_t$ at each fixed $t<1$, by truncating the geometric series. To pass to the actual slots of $L$, enlarge the family of tests in the localization theorem to all translates of its family. It still has size $\exp(o(j))$ since $\ln n=o(j)$. Uniformly in offsets $i$,

~~~math
   \frac{\#\{s:L_s\in A-i\}}{j}
           =\frac{|A\cap (A-i)|}{n/2}+o_{\Pr}(1) .
~~~

The maximum error is bounded and hence tends to zero also in mean. Averaging against $\mu_t$ gives $\mathbb E_j P_t(A)=1-o(1)$ by (7). If necessary shrink $A$ to $\lceil n/2\rceil$ by removing its least massive points. This costs only $o(1)$ by the size estimate. The complement now contains at least $\lfloor n/2\rfloor$ points, so

~~~math
                         B(t)\longrightarrow0
                                 \qquad(0\le t<1\text{ fixed}).       \tag{8}
~~~

The same inputs work at every fixed parameter. This proves sufficiency in (2), even when it is imposed at only an unbounded sequence of bit lengths.

## Abel and finite time

There is no cancellation between adjacent stopping times in the following comparison. Write $b(P)$ for the sum of the smallest $\lfloor n/2\rfloor$ masses of a probability on the cycle. It is the minimum of linear functions, hence concave and translation invariant. In particular convolution cannot decrease it. For $0\le t<t'<1$,

~~~math
       \mu_{t'}=\mu_t*
        \left(\frac{1-t'}{1-t}\delta_0+
                    \frac{t'-t}{1-t}\mu_{t'}\right)
~~~

by (1). Thus $B(t)$ is nondecreasing.

Let $C_K$ be the same expected bottom mass with stopping time uniform on $1,\ldots,K$. Coefficient comparison on this interval and the exact mass of the omitted tail give

~~~math
    K(1-t)t^{K-1} C_K
           \ \le\ B(t)\ \le\ K(1-t)C_K+t^K .                         \tag{9}
~~~

For the upper bound use a minimizing half for the finite average, then pay the entire tail. For the lower bound minimize after the pointwise comparison. Consequently (2) is equivalent to a positive uniform bound on $C_K$ at **one finite $K$**. In the forward direction choose $K$ with $t^K<c/2$. In the other direction take $t=1-1/K$ for $K\ge2$, or zero for $K=1$. The length of the input word remains unbounded.

Here the order of limits is decisive. Restrict just the bit lengths $n$ to primes. The step law then generates the position cycle at every input since it is supported on nonzero positions. At each such $n$ there are finitely many inputs. If $`B_n^*(t)`$ denotes their minimum, the unconditional and conditional conclusions are

~~~math
 \begin{aligned}
       \lim_{\substack{n\to\infty\\ n\ {\rm prime}}}
                          \lim_{t\uparrow1} B_n^*(t)&=\tfrac12,
      \\ \lim_{t\uparrow1}
         \limsup_{\substack{n\to\infty\\ n\ {\rm prime}}} B_n^*(t)&=0
                      \qquad\text{if uniform growth fails}.
 \end{aligned}
~~~

In the second line only strict positivity of the iterated limit would be needed to prove growth, by (2). This gives a direct formulation of the missing uniform Tauberian estimate.

## A renewal estimate that shortens the time scale

For any probability $\nu$ on $1,\ldots,h$ we have the stronger version of (3),

~~~math
 \boxed{\displaystyle
       B(t)\ge\frac1{4u}
        \left(\frac{u^2}{128}-
                (1-t)(\|\nu\|_\infty+3\|\nu\|_2^2)-t^h\right)_+.}   \tag{10}
~~~

Here the norms use counting measure. In particular on the long reductions above the sufficient mean stopping time for a lower bound proportional to $u$ drops from order $1/u^2$ to order $1/u$.

The ingredient is a pointwise bound for the renewal series on the **integers**. For any finite positive-step law $\nu$,

~~~math
              \sup_{l\ge1}\sum_{s\ge2}\nu^{*s}(l)
                                 \le3\sum_i\nu(i)^2 .                \tag{11}
~~~

Indeed let $f(w)=\sum_i\nu(i) w^i$. For $|v|<1$, putting $a=|v|^2$ gives

~~~math
  |1-v|^2\left(\Re\frac{v^2}{1-v}+\frac32|v|^2\right)
          =2(\Re v-a)^2+\tfrac12 a(1-a)\ge0 .
~~~

On $w=r e^{\mathrm i\theta}$ with $0<r<1$, use $v=f(w)$. The nonnegative function in parentheses has mean $\frac32\sum_i\nu(i)^2 r^{2i}$, since the analytic term has zero constant coefficient. Its Fourier coefficient at $l>0$ cannot exceed this mean in magnitude. The real part contributes $`\tfrac12 r^l\sum_{s\ge2}\nu^{*s}(l)`$ and the contribution of $|f|^2$ is also nonnegative, being a sum of products of nonnegative coefficients. Letting $r\uparrow1$ proves (11).

For the first $h$ steps, every residue has a unique possible positive representative in $[1,n]$. Apply (11) there, add the first step separately, and pay $t^h$ for the remaining stopping times. This proves (10) by (6).

On the selected long reductions $|b_i|\le\rho$ and the squared error for $a-b$ above gives $\max |a_i|\le\rho+O(\rho^{3/2})$. The normalizing sum on $1,\ldots,h$ is $(1+o(1))\rho$. Thus $`\|\nu\|_2^2\le\|\nu\|_\infty\le(8+o(1))u`$. Taking $1-t=u/65536$ gives $t^h=o(u^2)$ by the degree bound and (10) gives $B(t)\ge u/1024$ eventually. The margin still vanishes and the parameter still varies with the input.

## A bound in terms of the order and bit length alone

Write $`r=\mathop{\mathrm{ord}}_p(x)`$ and put

~~~math
       g=\max\left(\frac nr,\left(\frac{\ln\ln n}{\ln n}\right)^3\right).
~~~

At every sufficiently large eligible input, $R\gg g$. In particular there are absolute $c_1,c_2>0$ such that

~~~math
               \boxed{\displaystyle B(1-c_1 g^2)\ge c_2 g .}          \tag{13}
~~~

This proves a positive fixed margin when the order is at most any fixed multiple of the bit length. The same estimate holds with $g$ replaced by just the logarithmic term, giving one parameter depending only on bit length.

Here is the sharper inverse needed to get $g$ in place of $g^2$ on the right. Along any sequence with $R\to0$ let $D$ be the three-count deficit of the suffix as in the necessity proof. We have $0<D\le2\sqrt R$. Use the [unit selected from that deficit](three-neighbouring-counts-of-ordinary-subsets.md#a-unit-that-retains-the-comparison), with $L=\lceil n/\sqrt D\rceil$ and $T=5\ln(1/D)$. It has degree $o(n)$ and every row of the indicated minimizing lattice at width $2L$ vanishes at the unit. For this step use just the fair binary digits. Write $`Y_l^*,Y_l'`$ for the native and reduced readings at length $l$. The [conditional projection bound](an-early-endpoint-drop-forces-a-small-unit-of-controlled-degree.md#how-much-information-reduction-can-lose) gives

~~~math
   \mathsf H(Y_{2L}^*\mid Y_{2L}')\ll LT e^{-2T},
     \qquad I(X_0;Y_l^*\mid Y_l')\ll T e^{-2T}
                                    \quad\text{for some }L\lt l\le2L.
~~~

Indeed the second information is the successive difference of conditional entropies, by subtracting the first digit and rescaling. Let $`U_l^*,U_l'`$ be the two predictions of the first sign. Since reduction is a function of the native reading, conditional Pinsker and orthogonality give

~~~math
   \mathbb E (U_l^*)^2-\mathbb E (U_l')^2
       =\mathbb E(U_l^*-U_l')^2
       \le 2I(X_0;Y_l^*\mid Y_l')\ll R^5\ln(1/R).
~~~

Adding independent digits gives $\mathbb E (U_l')^2\le R$. For the native predictor the contracting linear form of variance $\rho=1-e^{-2H}$ has inner product $\rho$ with $`U_l^*`$ after adjoining the independent tail. This gives $`\mathbb E (U_l^*)^2\ge\rho`$. We have proved

~~~math
                          1-e^{-2H}\le R+O(R^5\ln(1/R)).              \tag{14}
~~~

The norm of $\beta^r-1$ and the [degree bound used for the three counts](three-neighbouring-counts-of-ordinary-subsets.md#a-lower-bound-and-an-abel-comparison) give $H\gg g$ since the selected unit has degree $o(n)$. This proves $R\gg g$ by contradiction since $g\le1$.

Now $u\ge c_0g$ for some absolute $c_0>0$. Choose $c_1<c_0^2/1024$. Then $(1-c_1 g^2)^h\le\exp(-c_1 g^2 h)=o(g^2)$ uniformly, by the logarithmic term. Formula (3) proves (13). Extending (13) to a fixed parameter and a fixed positive right side independently of $g$ remains the problem.
