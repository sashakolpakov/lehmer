# Entropy of the leading digits in a bounded recurrence

## Two losses from the digit count

Use the [proper box and surviving residues](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings). We allow any integer $B\ge2$. Let $m\ge1$, let $x\in\mathbb F_p^\times$ have order at least $\max(3,m^3)$, and suppose all words of length $m$ with digits from $0$ through $4B^2-1$ have distinct readings at $x$. Write

~~~math
   L=2B-1,\qquad
   D=\left\{\sum_{i=0}^{m-1} a_i x^i:
                   a_i\in\mathbb Z,\ |a_i|\le B-1\right\},
   \qquad W_r=\bigcap_{j=0}^r x^{-j}D .
~~~

The first bound holds for **every** such input and includes the binary case.

~~~math
             \boxed{\displaystyle |W_m|\le L^m (7/9)^{m/3}.}          \tag{1}
~~~

If $W_m$ has a nonzero member, the [unique rational transition](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-unique-rational-transition) gives a primitive integer polynomial $Q$ of degree $m$ with $Q(x)=0$. Its leading and constant coefficients are nonzero. Call a nonzero coefficient strictly between the two ends an interior tap. Write $t$ for their number.

For the next two bounds suppose $Q$ is **monic and reciprocal up to sign**. Then $t\ge1$ since $X^m\pm1$ is excluded by the order condition. We have

~~~math
          \boxed{\displaystyle
              \ln|W_m|\le m\ln B+O\left(\frac{m\ln(2t)}{t}\right).}  \tag{2}
~~~

Moreover, for absolute constants $T_0$ and $\delta>0$,

~~~math
         \boxed{\displaystyle
             t\ge T_0\quad\Longrightarrow\quad
             |W_{m+\lfloor m/2\rfloor}|\le (B e^{-\delta})^m .}      \tag{3}
~~~

Neither constant in (3) depends on the digit range. In particular at $B=2$ the bound drops strictly below $2^m$. We prove existence of these constants. At $B=2^k$ with growing $k$, the saving in (3) is linear in $m$. The [uniform exponential growth question](an-exact-counting-exponent-for-arbitrarily-slow-digit-growth.md#a-finite-problem-about-a-box-with-unique-readings) asks for a saving on the scale $mk$ for times of that order. We do not prove that repeated intervals give additive savings.

## The leading digits

Every visit has a unique word $g_j$ of degree below $m$ with signed digits of magnitude below $B$. Each move $Xg_j-g_{j+1}$ is a rational multiple of the same $Q$. The proof by eliminating the degree $m$ coefficient applies as soon as there are $m$ steps and a nonzero trajectory. Indeed literal shifting at all those steps would leave no nonzero word. The order hypothesis excludes a cyclotomic factor of $Q$ vanishing at $x$, by the order check in the cited transition argument.

Write $u_j$ for the coefficient of $X^{m-1}$ in $g_j$ just before the step. For any consecutive $m$ steps, their leading digits determine the starting word of those steps. In fact the $`k`$th leading digit in that block equals the original digit at $m-1-k$ plus a rational linear combination of the earlier leading digits. This follows by substituting $`g_{j+1}=Xg_j-u_j Q/\mathop{\mathrm{lc}}(Q)`$. The starting word determines the original residue since $x$ is invertible. Thus for a uniform random member of $W_r$ with $r\ge m$, **every** block of $m$ consecutive leading digits has entropy $\ln |W_r|$, using natural logs.

If $`|\mathop{\mathrm{lc}}(Q)|\ge2`$, each leading digit is a multiple of this coefficient by primitivity. This gives at most $(2\lfloor(B-1)/2\rfloor+1)^m$ trajectories. The same holds if $|Q(0)|\ge2$ by reversing time and the order of the word coordinates together, which replaces the transition polynomial by its reciprocal. This proves (1) in both cases.

Henceforth normalize $Q$ to be monic with unit constant coefficient. In decreasing order of exponents write

~~~math
              Q(X)=X^m+\sum_{s=1}^{m-1}c_s X^{m-s}+c_m,
               \qquad S=\{s:1\le s\lt m,\ c_s\ne0\}.
~~~

We also use $c_0=1$. Renumber any one block of $m$ leading digits as $u_0,\ldots,u_{m-1}$. Iteration along a word diagonal gives

~~~math
       \left|u_k+\sum_{1\le s\le b} c_s u_{k-s}\right|\le B-1
                \qquad(0\le b\le k\lt m).                               \tag{4}
~~~

Indeed the expression inside the absolute value is the digit at position $m-1-b$ in the word $b$ steps before step $k$.

Let $h_k=H(u_k\mid u_0,\ldots,u_{k-1})$ denote conditional entropy. For (1), by reversing both time and word if needed, we may choose $s\in S$ with $s\le m/2$. For each $s\le k<m$ put $v=u_k+\sum_{i<s,\ i\ge1}c_i u_{k-i}$. Both $v$ and $v+c_s u_{k-s}$ have magnitude at most $B-1$. Thus there are at most

~~~math
          \sum_{j=1-B}^{B-1} (L-|c_s j|)_+
              \le L^2-B(B-1)=:P
~~~

possible pairs $(u_{k-s},v)$. Their entropy is at least $h_{k-s}+h_k$, since revealing all digits before $k$ makes $v$ a translate of $u_k$. Pair consecutive indices disjointly along each chain of indices modulo $s$. Each chain has length at least two, so at least $m/3$ pairs are obtained. Each pair loses $\ln(L^2/P)$ from $2\ln L$. Since $P/L^2\le7/9$, this proves (1). If the only residue is zero the bound is immediate as well.

## The ranges of the partial sums

From now on $S=m-S$. List $S$ as $s_1<\cdots<s_t$ and use $s_0=0$. In a block let $t_k$ count the $s_i$ with $1\le s_i\le k$. Write

~~~math
        Y_{k,i}=\sum_{a=i}^{t_k} c_{s_a}u_{k-s_a}
             \quad(1\le i\le t_k+1),\qquad
        R_k=\max_i Y_{k,i}-\min_i Y_{k,i}.
~~~

The last sum is zero. These suffix sums have the same range as the partial sums in (4). Thus $R_k\le2B-2$, and conditional on all previous leading digits $u_k$ is confined to a known interval of $L-R_k$ integers. Put

~~~math
                    C_k=\mathbb E\ln(L-R_k)-h_k\ge0 .
~~~

To encode the earlier tapped digits, round the two extrema of the $Y_{k,i}$ outward to multiples of $b_0=\max(1,\lfloor B/t\rfloor)$. Let $E_k$ record the two rounded endpoints. Since the sums include zero, there are $O((1+t)^2)$ possible records. Let $w_k$ be the number of integers in this rounded interval. Then

~~~math
          H(E_k)\ll\ln(2t),\qquad
          R_k+1\le w_k\le R_k+1+2B/t .
~~~

When $b_0=1$ there is no rounding loss. Order the tapped digits from oldest to newest. For $1\le i\le t_k$ let $V_{k,i}$ denote the list of all older tapped digits, those at indices $k-s_j$ with $i<j\le t_k$. Define

~~~math
 \begin{aligned}
   A_{k,i}&=\mathbb E\ln w_k-H(u_{k-s_i}\mid E_k,V_{k,i}),
   \\ B_{k,i}&=H(u_{k-s_i}\mid V_{k,i})-h_{k-s_i}.
 \end{aligned}
~~~

Both numbers are nonnegative. Indeed the older tapped digits determine $Y_{k,i+1}$, so the next digit is specified by $Y_{k,i}$, an integer in the recorded interval. The second inequality is conditioning on more of the past. Since the record is determined by the tapped list, the chain rule gives

~~~math
        \sum_{i=1}^{t_k}(A_{k,i}+B_{k,i})
         =t_k\mathbb E\ln w_k+H(E_k)-\sum_{i=1}^{t_k}h_{k-s_i}.
~~~

Put $\rho_k=(R_k+1-B)/B$. Then $(L-R_k)w_k/B^2\le1-\rho_k^2+4/t$. Add $t_k C_k$ and sum over $k$. The coefficient of each $h_j$ on the right is $-(t_j+t_{m-1-j})=-t$ by symmetry. Also $\sum_k t_k=mt/2$. Using $\ln z\le z-1$ we obtain

~~~math
 \boxed{\displaystyle
   \sum_k t_k(C_k+\mathbb E\rho_k^2)
       +\sum_k\sum_{i=1}^{t_k}(A_{k,i}+B_{k,i})
   \le t\big(m\ln B-H(u_0,\ldots,u_{m-1})\big)+O(m\ln(2t)).}          \tag{5}
~~~

This proves (2).

## What equality would require of consecutive digits

Suppose (3) fails. There is then a sequence with $t\to\infty$ and $\ln|W_{m+\lfloor m/2\rfloor}|\ge m\ln B-o(m)$. Allow $B$ to vary freely along this sequence. Take a uniform surviving residue. We work with the two blocks starting at steps $0$ and $\lfloor m/2\rfloor$, each renumbered from zero. The left side of (5) is $o(mt)$ for each block.

Within one block define the scaled variables, conditional means and residuals by

~~~math
        U_j=u_j/B,\qquad
        M_j=\mathbb E[U_j\mid u_0,\ldots,u_{j-1}],
             \qquad \xi_j=U_j-M_j .
~~~

Let $\nu_B$ denote the uniform law on the $B$ points $(i-(B-1)/2)/B$ for $0\le i<B$. Our aim is to prove, in the first block, that for one common integer $a=o(m)$ with $a>0$ and one sign $\eta$,

~~~math
 \begin{aligned}
  &\frac1m\sum_{j=0}^{m-1}
     \mathbb E\, d_1\big(\mathcal L(\xi_j\mid u_0,\ldots,u_{j-1}),\nu_B\big)=o(1),

  \\ &\frac1m\sum_{a\le j\lt m}
                   \mathbb E|U_j-\xi_j-\eta\xi_{j-a}|=o(1).
 \end{aligned}                                                       \tag{6}
~~~

Here $d_1$ is the least expected absolute difference over couplings. We give the details because the conditional laws in (6) permit tests at offsets that vary with the recurrence.

We will repeatedly use three elementary estimates.

* A variable on an interval of $w$ integers with entropy $h$ has total variation distance at most $\sqrt{(\ln w-h)/2}$ from the uniform distribution, by Pinsker's inequality. With conditioning, use this in each fiber and average by Cauchy–Schwarz. The same argument compares conditional laws for nested histories when the entropy drop is small, since that drop is the mean relative entropy between the two laws.
* After centering and dividing by $B$, the uniform law on such an interval is within $|w-B|/B$ of $\nu_B$ in $d_1$. For $w\ge B$ use the same uniform real number $v\in[0,1)$ and take $\lfloor wv\rfloor,\lfloor Bv\rfloor$, whose difference lies between $0$ and $w-B$. The other order follows by symmetry.
* All normalized digits and all centered normalized sums used below are bounded by absolute constants. A total variation error therefore gives at most a constant times that error in $d_1$. Mixtures of couplings give the corresponding bounds when conditioning on less information.

### A common pair of taps

Choose integers $q\to\infty$ sufficiently slowly with $q=o(t)$. We can select $t/8\le i\le t/4$ with $s_{i+q}-s_i=o(m)$ and, in both blocks,

~~~math
 \sum_{k=s_{i+q}}^{m-1}
 \left(\mathbb E\rho_k^2+
           \sum_{\ell=i}^{i+q}(A_{k,\ell}+B_{k,\ell})\right)=o(m).   \tag{7}
~~~

Indeed the first sum without the inner terms is $o(m)$ uniformly for these choices since $t_k\ge t/8$. The average of the inner sums over $i$ is $o(m)$ if $q$ increases slowly enough, by (5) and counting each term at most $q+1$ times. The average span is $O(qm/t)$ by summing consecutive gaps. Choose one index by adding the nonnegative errors. In particular $s_{i+q}\le m/2$ eventually by symmetry.

We have $|c_{s_i}|=|c_{s_{i+1}}|=1$. Otherwise, at such an index $\ell$, given the record and older digits there are at most $\lceil w_k/2\rceil$ possible values of $Y_{k,\ell}$ since their differences are multiples of $c_{s_\ell}$. For $w_k\ge2$ this loses at least $\ln(3/2)$ from $\ln w_k$. The probability of $w_k=1$ tends to zero on average by (7), since then $|\rho_k|\ge1/2$. This contradicts (7) on at least half the block.

Fix one block and average over $s_{i+q}\le k<m$. In the rest of this subsection all errors tending to zero refer to this average and expectation in the random trajectory. Given $E_k$ and $V_{k,i+q}$, the joint law of $Y_{k,i+q},\ldots,Y_{k,i}$ is within $o(1)$ in mean total variation of independent uniforms on the recorded interval. Indeed its mean relative entropy to that product is $\sum_{\ell=i}^{i+q} A_{k,\ell}$ by the chain rule, since the $Y$ values and the corresponding digits determine each other given the older digits. Write $Z_\ell$ for $Y_{k,\ell}$ minus the midpoint of the recorded interval, divided by $B$. In particular

~~~math
        \mathbb E\left|\frac1{q-1}\sum_{\ell=i+2}^{i+q} Z_\ell\right|
                     =o(1)                                           \tag{8}
~~~

on average, by boundedness and the variance of the independent centered average. For $\ell=i,i+1$, the conditional law of $Z_\ell$ given $E_k,V_{k,\ell}$ is also within $o(1)$ of $\nu_B$ in mean $d_1$, using (7), the entropy loss $A_{k,\ell}$ and $|w_k/B-1|\le|\rho_k|+2/t$.

For either such $\ell$ the quantity

~~~math
         Z'_{\ell+1}=\frac{1}{q-1}\sum_{v=i+2}^{i+q}
                            (Y_{k,\ell+1}-Y_{k,v})/B
~~~

is known from the older tapped digits **without** the record. By (8), $`Z_{\ell+1}-Z'_{\ell+1}=o(1)`$ in mean absolute value. Set $j=k-s_\ell$ and $c=c_{s_\ell}$. The identity $U_j=c(Z_\ell-Z_{\ell+1})$ now gives

~~~math
         \mathbb E\,d_1\big(\mathcal L(U_j\mid V_{k,\ell}),
                               \nu_B-c Z'_{\ell+1}\big)=o(1).
~~~

The notation on the right of the distance means translation of the law. This estimate uses symmetry of $\nu_B$ and averaging out the record. By $B_{k,\ell}$ and (7), replacing $V_{k,\ell}$ by the entire past of $u_j$ preserves the estimate. Taking means gives $\mathbb E|M_j+cZ_{\ell+1}|=o(1)$. Thus

~~~math
         \mathbb E|\xi_j-c Z_\ell|=o(1),\qquad
         \mathbb E\,d_1\big(\mathcal L(\xi_j\mid u_0,\ldots,u_{j-1}),
                                                \nu_B\big)=o(1).
~~~

Using both indices at the same $k$ yields $M_{k-s_i}=\eta\xi_{k-s_{i+1}}+o(1)$ in mean absolute value, with $\eta=-c_{s_i}c_{s_{i+1}}$. Put $a=s_{i+1}-s_i=o(m)$. The indices $j=k-s_i$ cover the first half of the block apart from $o(m)$ initial indices, since $s_{i+q}-s_i=o(m)$ and $s_i\le m/2$. This proves both estimates of (6) on that half for each of the two blocks.

### Combining the two blocks

Use the original indexing of the first block. On its second half $t_j\ge t/2$ apart from a possible middle index, so $\sum(C_j+\mathbb E\rho_j^2)=o(m)$ there. The conditional law of $u_j$ given its past is therefore close on average in total variation to the uniform law on the interval in (4), whose length in integers is $L-R_j=B(1-\rho_j)$. After dividing by $B$ and centering at its conditional mean, the first estimate of (6) follows on this half as well.

At each index of the overlap let $M'_j,\xi'_j$ be computed using only the past within the second block. The two histories are nested. Therefore

~~~math
                 \mathbb E|M_j-M'_j|^2
                      =\mathbb E[(\xi'_j)^2]-\mathbb E[\xi_j^2] ,
~~~

where the terms on the right are second moments. Their averages over the overlap both equal the second moment of $\nu_B$ up to $o(1)$ by the first estimate for each history and boundedness. An unmatched index from rounding the halfway point has negligible effect. Thus $M'_j$ can be replaced by $M_j$ and $\xi'_j$ by $\xi_j$ on the overlap in mean absolute value. Use the second estimate for the first half of the second block and discard at most $a+1=o(m)$ indices at its ends. This completes (6).

## The tap pattern forced by the conditional laws

One consequence of (6) is that for any bounded number of **distinct** indices obtained by translating a fixed list of offsets, the corresponding $\xi_j$ can be coupled to independent samples of $\nu_B$ with total mean absolute error $o(1)$, averaged over any interval of translates of length comparable to $m$ for which the indices fit. The offsets may vary with $m$. Indeed proceed chronologically, coupling each residual to a fresh uniform sample conditionally on its past, using independent extra randomness for the couplings. The conditional marginal of each new sample is $\nu_B$ even given the earlier samples. The errors sum to $o(1)$ by the first bound in (6), since each offset visits each index at most once.

Take $3m/4\le k\le 7m/8$. For any delay $`s\in S\cup\{0\}`$ with $s\le m/2$, the digit $U_{k-s}$ in this range can therefore be replaced by

~~~math
                   Z_{k-s}+\eta Z_{k-s-a},                            \tag{9}
~~~

where all $Z_j$ at distinct indices are independent samples of $\nu_B$, and the mean absolute error averaged over $k$ is $o(1)$. This follows from both parts of (6). It works jointly for any two chosen delays using the same sample for a repeated index. All required indices fit for large $m$. Also $(R_k+1-B)/B=o(1)$ in mean absolute value on this interval.

Set $b=(B-1)/(2B)\ge1/4$. At either endpoint of the support of $\nu_B$, an interval of length $1/16$ extending into the support has probability at least $1/16$, by equally spaced counting. Thus (9) can have magnitude at least $2b-1/8$ with probability bounded below. For $s>0$, (4) gives $|c_s U_{k-s}|\le R_k/B$. If $|c_s|\ge2$, this would imply $|U_{k-s}|\le b+o(1)$ in the sense of the upper bound with error tending to zero in mean. This contradicts the preceding probability estimate. Hence all the taps in the first half have magnitude one. This reasoning is uniform over the chosen delay, so a single violating tap on each of a subsequence would already be impossible.

For any consecutive delays $s<s'$ in $`S\cup\{0\}`$ with $s'\le m/2$ we have

~~~math
      |c_s U_{k-s}+c_{s'} U_{k-s'}|
          \le \max\{R_k/B,(B-1)/B\}=2b+o(1)
~~~

with the same convention for the error. For $s>0$ take a difference of two partial sums. For $s=0$ use (4). Substituting (9), if $s'-s\ne a$ there are four distinct indices, each with coefficient of magnitude one. If $s'-s=a$ but $\eta c_s+c_{s'}\ne0$, the three resulting coefficients have absolute values $1,2,1$. In both cases independent samples within $1/16$ of the appropriate signed endpoints give magnitude at least $4b-1/4$ with probability at least $16^{-4}$. This exceeds $2b$ by at least $1/4$, a contradiction. Thus **every** gap in the first half is $a$, and every successive coefficient ratio is $-\eta$.

Finally put $\epsilon=-\eta$ and write $ha$ for the last such delay, with $h$ an integer. In the polynomial in the delay variable $z$, the first half is $F(z)=\sum_{j=0}^h(\epsilon z^a)^j$. If $ha<m/2$, reciprocity gives the full polynomial as

~~~math
                  F(z)(1\pm\epsilon^h z^{m-ha}).
~~~

If $ha=m/2$, the nonzero middle coefficient forces positive reciprocity and the full polynomial is $\sum_{j=0}^{2h}(\epsilon z^a)^j$. In either case all roots are roots of unity, contrary to the order hypothesis. This rules out the sequence violating (3).
