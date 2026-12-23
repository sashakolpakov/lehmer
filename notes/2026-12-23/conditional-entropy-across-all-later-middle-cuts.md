# Conditional entropy across all later middle cuts

A sum of two independent readings at one width pays for the decreases in the normalized binary count at **all later widths at the same multiplier**. The input can be uniform on the distinct readings, so the upper bound for the payment uses just the number of sums with three copies. We first give the exact inequality with finite fiber sizes and then apply the [middle-state test](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#expansion-against-every-subset).

## The finite experiment

Take an odd prime $p$ of $N$ bits, a multiplier $x$ of order at least $N$, and $`J=\lfloor\log_2 N\rfloor`$. All the following readings are in the same prime field. Use nats and put

~~~math
 \begin{aligned}
 n_j&=2^j,\qquad A_j=\sum_{t=0}^{n_j-1}\{0,x^t\},\qquad
 S_j=\ln|A_j|,\qquad s_j=S_j/n_j,\qquad \ell_j=\ln(1/s_j),
 \\ \delta_j&=s_j-s_{j+1}\ge0,\qquad Z_j=2S_j-S_{j+1}=2n_j\delta_j,
 \\ C_j&=A_j-A_j,\qquad
 D_j=\{u\in C_j:x^{n_j}u\in C_j\}.
 \end{aligned}
~~~

The index on $`A_j,S_j`$ here is the dyadic exponent. At a starting index $`I<J`$ choose any random variable $U$ supported on $`A_I`$ and let $`U_0,\ldots,U_k`$ be independent copies. Write

~~~math
 F_k(U)=\mathsf H\big((U_t+2U_{t-1})_{t=1}^k\big)-k\mathsf H(U),
 \qquad d(U)=S_I-\mathsf H(U).
~~~

For $k=1$, this is the Shannon entropy gained by adding twice an independent copy. For every $k$,

~~~math
  F_k(U)=\mathsf H(U)-\mathsf H(U_0\mid (U_t+2U_{t-1})_{t=1}^k),
  \qquad 0\le F_k(U)\le kF_1(U).
~~~

Indeed the outputs and $`U_0`$ determine the inputs, and the upper bound follows by marginal subadditivity.

Choose any nondecreasing positive integer sequence $`a_j`$ for $`I\le j<J`$. Define

~~~math
 \begin{aligned}
 w_j&=\min(1,k/a_j),
 \\ M_j&=\min_{1\le l\le a_j}\max_{z\in\mathbb F_p}
       \#\{(u,v)\in D_j^2:u-(-2)^l v=z\}.
 \end{aligned}
~~~

**Finite inequality.** For all $k\ge1$,

~~~math
 \boxed{\displaystyle
   \sum_{j=I}^{J-1}w_j\left(\delta_j-\frac{\ln M_j}{2n_j}\right)
              \le\frac{F_k(U)+w_I d(U)}{n_I}.}                       \tag{1}
~~~

In particular, one need not have equal multiplicities of the binary readings. The initial distribution is free, and the later distributions in the proof will usually differ from the corresponding uniform laws.

## Conditioning on the long words

Start with $`X_I`$ of law $U$. Given $`X_j`$, take independent copies $B,V$ of this law and give $`X_{j+1}`$ the law of

~~~math
                  T=B+x^{n_j}V.
~~~

Thus $`X_j`$ is supported on $`A_j`$. Set $`h_j=\mathsf H(X_j)`$ and $`z_j=2h_j-h_{j+1}=\mathsf H(V\mid T)`$. Each conditional support of $V$ given $T$ is a subset of a translate of $`D_j`$, by subtracting one possible pair from all possible pairs at this output.

Fix $j$ and take independent copies $`(B_t,V_t,T_t)`$ indexed by $t\ge0$. For a sequence $Q$ write $`Y_m(Q)=(Q_t+2Q_{t-1})_{t=1}^m`$. Put

~~~math
  R_m=\mathsf H(Y_m(V)\mid T_0,\ldots,T_m)-m z_j.
~~~

The same inversion given the first input yields

~~~math
  R_m=z_j-\mathsf H(V_0\mid Y_m(V),T_0,\ldots,T_m).
~~~

Consequently $`R_0=0`$ and $`R_m`$ is nondecreasing. It is also concave in $m$. Indeed the successive increments are

~~~math
 \mathsf H(V_m+2V_{m-1},T_m\mid Y_{m-1}(V),T_0,\ldots,T_{m-1})
                  -\mathsf H(T)-z_j .
~~~

Dropping the earliest pair of observations in the conditioning at step $m+1$ gives the preceding bound by stationarity.

Choose $l$ attaining the minimum in $`M_j`$. The outputs $`Y_l(V)`$ determine $`V_l-(-2)^l V_0`$ by cancellation. Given all the $`T_t`$ through this step the endpoint supports lie in fixed translates of $`D_j`$. Thus at most $`M_j`$ endpoint pairs are possible, and the initial value determines all the other inputs. It follows that

~~~math
                   R_k\ge w_j R_{a_j}\ge w_j R_l\ge w_j(z_j-\ln M_j).            \tag{2}
~~~

Independence of the two length-$`n_j`$ blocks gives

~~~math
 \begin{aligned}
  2\mathsf H(Y_k(V))
      &=\mathsf H(Y_k(B),Y_k(V))
      \\ &=\mathsf H(Y_k(T))+\mathsf H(Y_k(V)\mid Y_k(T))
      \\ &\ge\mathsf H(Y_k(T))+\mathsf H(Y_k(V)\mid T_0,\ldots,T_k).
 \end{aligned}
~~~

Subtracting the marginal terms and using (2) proves

~~~math
            2 F_k(X_j)-F_k(X_{j+1})\ge w_j(z_j-\ln M_j).
~~~

Divide by $`2n_j`$ and sum. The left side telescopes to at most $`F_k(U)/n_I`$. On the right, since $`w_j`$ decreases weakly, summation by parts gives

~~~math
  \sum_{j=I}^{J-1}w_j
       \left(\frac{h_j}{n_j}-\frac{h_{j+1}}{n_{j+1}}\right)
    \ge \sum_{j=I}^{J-1}w_j\delta_j-\frac{w_I d(U)}{n_I}.
~~~

Every later entropy deficit has nonnegative coefficient. This proves (1).

## A bound using just the initial additions

Assume $`s_I`$ sufficiently small. Then $I\ge16$ by choosing the absolute cutoff small enough, and the same rate cutoff holds at every later index. With $`a_j=j+2`$ we have

~~~math
                         \ln M_j\ll Z_j/\ell_j.                       \tag{3}
~~~

Here is a detail about the endpoint in this claim. In the [proof of (19)–(20)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-single-addition-test-on-the-middle-states), write $d$ for the degree at this width and $X$ for the excess over the fitted log measure. That proof bounds **each** log fiber for scalar $2^l$ by
$`(X-dl\ln 2)_++O(Z_j/\ell_j)`$ when $`dl\ln2\le5S_j`$. Both signs work by symmetry. Choose the largest such $l\le j+2$, which exists since $`d\ll Z_j/\ell_j`$. If $`l<j+2`$ then $`dl\ln2>5S_j-d\ln2>S_j`$. Otherwise norm packing gives $`X\le d\ln(1+2n_j)\le dl\ln2`$. This proves (3) by the minimum defining $`M_j`$.

Consequently (1) gives, at every such $I$ and every $k\ge1$,

~~~math
 \boxed{\displaystyle
   (1-O(1/\ell_I))\sum_{j=I}^{J-1}\min(1,k/(j+2))\,\delta_j
     \le \frac{F_k(U)+\min(1,k/(I+2))d(U)}{n_I}.}                    \tag{4}
~~~

At $k=1$ one can also use $`a_j=\lceil j/2+4\log_2 j+2\rceil`$. The [sharper endpoint estimate](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#expansion-against-every-subset) gives $`\ln M_j\ll Z_j/\ell_j+S_j/j^4`$. It follows that

~~~math
 \left(2-O\left(\frac1{\ell_I}+\frac{\ln I}I\right)\right)
            \sum_{j=I}^{J-1}\frac{\delta_j}{j}
  \le \frac{F_1(U)+d(U)/a_I}{n_I}+O(s_I/I^4).                       \tag{5}
~~~

Now take $U$ uniform on $`A_I`$. Then $d(U)=0$ and, with $`3A_I`$ the sum of three copies,

~~~math
           F_1(U)\le \ln|3A_I|-S_I\ll Z_I/\ell_I
~~~

by the [ordinary alphabet bound (5)](reversal-products-and-folded-binary-sums-at-every-prime.md#two-coordinates-and-one-direction). Thus (4) gives a bound without any additive remainder,

~~~math
 \boxed{\displaystyle
      \sum_{j=I}^{J-1}\frac{\delta_j}{j+2}
      \ll \frac{\mathsf H(U+2U')-\mathsf H(U)}{n_I}
      \ll \frac{\delta_I}{\ell_I},}                                 \tag{6}
~~~

where $U'$ is an independent copy. The first inequality also holds with any law on $`A_I`$ after adding $d(U)/(I+2)$ to the numerator. The second uses uniformity.

## How late can a further decrease be?

Use (6) separately at each starting index $i\ge I$, resetting the law to uniform on $`A_i`$ each time. The multiplier is unchanged. Summing gives

~~~math
     \sum_{j=I}^{J-1}\frac{j-I+1}{j+2}\delta_j
                         \ll\frac{s_I-s_J}{\ell_I}.
~~~

In particular for $I\le u\le J$,

~~~math
   s_u-s_J\ll \frac{u+2}{(u-I+1)\ell_I}(s_I-s_J).                    \tag{7}
~~~

There are absolute constants $c>0$ and a sufficiently small rate cutoff such that

~~~math
 \boxed{\displaystyle
       s_u-s_J\le 2(s_I-s_J)
              \left(\frac{I+2}{u+2}\right)^{c\ell_I}.}               \tag{8}
~~~

Indeed, from a current index $v\ge I$ move ahead $`\lceil C(v+2)/\ell_I\rceil`$ indices for a large absolute $C$. Each full step through $u$ at least halves $`s_v-s_J`$ by (7) and $`\ell_v\ge\ell_I`$. The ratio of the new index plus two to $v+2$ is at most $`1+(C+1)/\ell_I`$ since $`\ell_I\le I+2`$ by $`S_I\ge\ln2`$. Counting full steps and allowing one more step to pass $u$ proves (8).

This controls decreases after the first small rate at a fixed multiplier. It permits that first small rate to occur very late, and it does not compare successive minimizing multipliers. Uniform exponential growth remains open.

## Entropy of ordinary independent sums

The multiplier two in an output can be removed by using several independent coordinates. This gives a bound for the Shannon entropy of sums of ordinary independent copies. It also locates a gain under one ordinary doubling among a bounded number of convolution powers.

Fix one small-rate index $`j<J`$. Let $V$ be any random variable supported on $`D_j`$ whose law is symmetric, and let

~~~math
         h=\mathsf H(V),\qquad
         h_q=\mathsf H(V_1+\cdots+V_q)
~~~

for independent copies. At this index take the degree $d$ and excess $X$ as in the proof of (3). For **every integer** $q\ge3$,

~~~math
 \boxed{\displaystyle
   2\max\left(1,\left\lceil\frac{X}{d\ln(q-1)}\right\rceil\right)
                           (h_q-h)\ge h-O(Z_j/\ell_j).}              \tag{9}
~~~

The constant is independent of $q$. There is also an estimate with no field quantities,

~~~math
 \boxed{\displaystyle
    2\left\lceil\frac{j/2+4\log_2 j+2}{\log_2(q-1)}\right\rceil
           (h_q-h)\ge h-O\left(\frac{Z_j}{\ell_j}
                                      +\frac{S_j}{j^4}\right).}        \tag{10}
~~~

The entropy is for independent summands, so an estimate of the size of their support alone would not give these lower bounds.

### A matrix with a prescribed number of signs

For an integer $r\ge1$ construct a symmetric matrix by

~~~math
    W_1=(1),\qquad
    W_{r+1}=\begin{pmatrix} W_r & I \\ I & -W_r\end{pmatrix}.
~~~

Every row of $`W_r`$ has $r$ signs and all other entries zero. By induction $`W_r^2=rI`$. Block diagonal repetition gives the same two properties in any dimension divisible by $2^{r-1}$.

Put $R=q-1$ and choose any integer $m\ge1$. Write $L=\min(X/d,m\ln R)$. Choose $`r_1,\ldots,r_m`$ from $1,\ldots,R$ with

~~~math
          e^L\le P=\prod_{a=1}^m r_a\le 2 e^L.
~~~

Indeed use $\lfloor L/\ln R\rfloor$ copies of $R$, round the remaining factor up if another slot is available, and fill with ones. Since $`d\ll Z_j/\ell_j`$ and $`X\le S_j`$, we have $`d\ln P\le X+d\ln2\le 5S_j`$. The [four-channel fiber estimate (19)–(20)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-single-addition-test-on-the-middle-states) therefore bounds the log maximum fiber of $u-Pv$ on $`D_j^2`$ by

~~~math
                  (X-dm\ln R)_++O(Z_j/\ell_j).
~~~

Use common dimension $b=2^{R-1}$ for all matrices, with repetitions as needed. Take $2m+1$ vectors $`B_0,\ldots,B_{2m}`$ with all coordinates independent of law $V$. For $a=1,\ldots,m$ form the two outputs

~~~math
        B_{2a-1}+W_{r_a}B_{2a-2},\qquad
        B_{2a}+W_{r_a} B_{2a-1}.
~~~

Subtract the matrix times the first output from the second to obtain $`B_{2a}-r_a B_{2a-2}`$. All outputs therefore determine $`B_{2m}-P B_0`$. The log number of possible pairs of endpoints is at most $b$ times the last fiber bound, by applying it coordinate by coordinate. The first endpoint determines every input given the outputs.

Every individual output coordinate has entropy $`h_{1+r_a}\le h_q`$, by symmetry and monotonicity of entropy under independent addition. Thus the entropy of the full input is at most the sum of the output entropies and the log fiber bound,

~~~math
        (2m+1)b h\le 2mb h_q+
                  b\left((X-dm\ln R)_++O(Z_j/\ell_j)\right).
~~~

The dimension cancels exactly. Choosing $m$ as in (9) proves that estimate. For (10) choose the stated ceiling instead. When $`d\ge n_j/j^8`$ the [determinant estimate used in (17)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-single-addition-test-on-the-middle-states) gives $`X\le d(j/2+4\log_2 j+2)\ln 2`$. Otherwise $`X\ll S_j/j^4`$ by norm packing and the degree floor. This proves (10).

### An ordinary doubling among a bounded number of powers

Write $`b_j=\ln|D_j|`$ and consider any sequence of small-rate indices with $`s_j\to0`$ and $`S_j/j^4=o(b_j)`$. Take any symmetric law with $`h\ge c b_j`$ for a fixed $c>0$. This includes the uniform law on $`D_j`$. For every fixed $`0<\epsilon<1`$ choose an integer $t\ge 4/\epsilon$. For all sufficiently far terms there is a $`0\le v<t`$ with

~~~math
 \boxed{\displaystyle
      h_{2^{v+1}}-h_{2^v}\ge(1-\epsilon)\frac{h_{2^v}}{j}.}          \tag{11}
~~~

Indeed use $q=2^t$ in (10), where $`Z_j\le b_j`$ by the middle-state count. Then

~~~math
             h_{2^t}\ge h\left(1+
                    \frac{\log_2(2^t-1)-o(1)}{j}\right).
~~~

Failure at every $v$ would give $`h_{2^t}\le h(1+(1-\epsilon)/j)^t`$, impossible since $`\log_2(2^t-1)\ge t-1>t(1-\epsilon)`$. Thus (11) uses just a sum of two independent copies of one convolution power. Its index $v$ may depend on the law and the width. The next section shows how to take $v=0$ by optimizing over pairs of laws.

To see the scope of the hypotheses, sample $j$ with weight $`b_j/S_j`$ over the small-rate indices as in the [middle-state estimate (2)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-bound-on-the-states-that-survive). If the total weight tends to infinity, the weight with $`\ell_j`$ bounded stays bounded by telescoping. For each fixed $C$ the weight with $`b_j\le C S_j/j^4`$ is also bounded. Thus (11) holds with probability tending to one. Uniform exponential growth would follow from a strict reverse bound at all $t$ doublings for just one such symmetric law at each index in a fixed positive fraction of this weight. The needed reverse estimate remains open.

## One ordinary sum of two arbitrary laws

There is in fact a lower bound for the first doubling. It applies to every pair of independent random variables $U,V$ supported on $`D_j`$, with no symmetry assumption. Set $`b=b_j`$, $`\ell=\ell_j`$ and $\bar h=(\mathsf H(U)+\mathsf H(V))/2$. For sufficiently small $`s_j`$,

~~~math
 \boxed{\displaystyle
 j\big(\mathsf H(U+V)-\bar h\big)
    \ge \bar h-O\left(\frac{b}{\ln\ell}+\frac{S_j}{j^4}\right).}      \tag{12}
~~~

The same holds for the difference by symmetry of the set. For example, at a fixed positive fraction of the weight described after (11), just one law of entropy at least $c b$ with first doubling gain below $(1-\epsilon)$ times its entropy divided by $j$ would imply uniform growth. The constants $c,\epsilon$ here must be positive and fixed. That reverse estimate is open.

### Allowing sums of several states

For a law $P$ on $`m D_j`$ and independent copies $`P_1,P_2,\ldots`$ of a variable with this law, use

~~~math
  L_q(P)=\max_{1\le r\le q,\ \sigma_i\in\{-1,1\}}
                 \mathsf H\left(\sum_{i=1}^r \sigma_i P_i\right).
~~~

We also write $\mathsf H(P)$ for its entropy. For integers $m\ge1$ and $q\ge3$,

~~~math
 \begin{aligned}
   \ln|mD_j|&\le b+O(b\ln(2m)/\ell),
  \\ 2\left\lceil\frac{j/2+4\log_2 j+2}{\log_2(q-1)}\right\rceil
        (L_q(P)-\mathsf H(P))
      &\ge \mathsf H(P)-O\left(\frac{b\ln(2m)}{\ell}
                                  +\frac{S_j}{j^4}\right).
 \end{aligned}                                                       \tag{13}
~~~

Indeed the [unit cell argument for (5)](reversal-products-and-folded-binary-sums-at-every-prime.md#two-coordinates-and-one-direction) bounds the log size of $`rA_j`$ by $`S_j+O((Z_j/\ell)\ln(2r))`$ with an absolute constant. The containing zonotope has dimension $`O(Z_j/\ell)`$ and is enlarged by at most a factor $r+1$ on each axis. In the representative injection for [the middle-state count (3)](a-finite-list-of-tests-for-the-middle-state-at-every-prime.md#a-common-lift-at-the-original-prime-size) use $`m D_j`$ in place of $`D_j`$. The target in each coordinate is now $`A_j+m C_j`$, a translate of $`(2m+1)A_j`$. Likewise in the injection for the four-channel estimate, differences of states in $`mD_j`$ and their prescribed images lie in $`2m C_j`$, giving the target $`(4m+1)A_j`$ up to translation. These are the only changes needed in (10) after bounding each output entropy by $`L_q(P)`$. This proves (13).

### Optimizing with a small penalty

Write $\lambda=1/j$ and let $d(X,Y)=\mathsf H(X+Y)-(\mathsf H(X)+\mathsf H(Y))/2$ for independent variables. This is nonnegative by conditioning. Use

~~~math
       B=\lfloor\sqrt\ell\rfloor,\qquad
       t=\lfloor(\ln\ell)/10\rfloor,\qquad q=2^t .
~~~

Decrease the rate cutoff so $t\ge2$. Over integers $0\le a\le B$ and independent laws on $`2^a D_j`$, minimize

~~~math
       d(X,Y)-\lambda\frac{\mathsf H(X)+\mathsf H(Y)}2
                                      +2\lambda b a/B .
~~~

There is a minimizer by compactness. Its value is nonpositive by testing point masses at zero with $a=0$. By (13) each available entropy is at most $(1+O(1/\sqrt\ell))b$. Thus at a minimizer $a\le 3B/4$ for large $\ell$. Fix this minimizer and put

~~~math
       h_0=\tfrac12(\mathsf H(X)+\mathsf H(Y)),\qquad
       D=d(X,Y),\qquad S=X+Y .
~~~

In particular $`D\le \lambda h_0`$. Every independent pair $X',Y'$ supported on $`2^{a+t+2} D_j`$ satisfies

~~~math
  \mathsf H(X'+Y')\ge
    (1+\lambda)\frac{\mathsf H(X')+\mathsf H(Y')}{2}
                       +D-\lambda h_0-\eta,\qquad
  \eta=2\lambda b(t+2)/B.                                             \tag{14}
~~~

Indeed the additional $t+2$ steps fit within $B$. The last error can be omitted for pairs already supported on $`2^a D_j`$.

### Swapping the second summands

For an arbitrary variable $C$ write $G(C)=\mathsf H(C+C')-\mathsf H(C)$ with $C'$ an independent copy. Take independent $A,B'$ supported on $`2^{a+t+2}D_j`$, and a second independent pair $A',B''$ of the same laws. Put $T=A+B'$ and $T'=A'+B''$. Then

~~~math
 \begin{aligned}
 \mathsf H(A+B''\mid T,T')
       &\le \mathsf H(A+B''\mid T+T')
        =\mathsf H(T)-G(T).
 \end{aligned}
~~~

The equality uses the two independent sums $A+B''$ and $A'+B'$ with the same law as $T$. Given $T,T'$, the crossed summands $A,B''$ are independent, so (14) applies to their conditional laws. Both mean conditional entropies equal $\mathsf H(A)+\mathsf H(B')-\mathsf H(T)$ by inversion given the sum. Hence

~~~math
 G(T)\le (2+\lambda)d(A,B')-D+
          \lambda\left(h_0-\frac{\mathsf H(A)+\mathsf H(B')}2\right)+\eta .
                                                                         \tag{15}
~~~

First take $A,B'$ of laws $X,Y$, omitting the last error. This gives $G(S)\le(1+\lambda)D$. Now put $`H_r=\mathsf H(S_1+\cdots+S_r)`$ for independent copies of $S$, and $`g_v=H_{2^{v+1}}-H_{2^v}`$. With $A,B'$ independent copies of the sum of $2^v$ such variables, the supports are contained in $`2^{a+v+1}D_j`$ and $`H_{2^v}\ge H_1\ge h_0`$. Thus

~~~math
     g_0\le(1+\lambda)D,\qquad
     g_{v+1}\le(2+\lambda)g_v-D+\eta\qquad(0\le v\lt t).
~~~

Subtract $D$ and iterate. Since $\ell\le j+2$ and $D\ll b/j$,

~~~math
      g_v\le D+O(3^t(\lambda D+\eta))
                       \le D+O(b/(jt))\qquad(0\le v\le t).             \tag{16}
~~~

### From signed sums back to the minimizing pair

For independent $A,C,E$ one has

~~~math
          \mathsf H(A-C)\le \mathsf H(A+E)+\mathsf H(C+E)-\mathsf H(E).
~~~

Indeed the pair of sums determines the difference, and its entropy conditional on the difference is at least $\mathsf H(E)$ by conditioning further on $A,C$. Take $A,C$ to be sums of at most $q$ copies of $S$ each, allowing empty sums, and take $E$ to be a sum of $q$ fresh copies. Then

~~~math
   L_q(\mathcal L(S))-H_1\le 2H_{2q}-H_q-H_1
                 =\sum_{v=0}^{t-1}g_v+2g_t
                 \le (t+2)D+O(b/j).                                 \tag{17}
~~~

Apply (13) to $S$ with $m=2^{a+1}$. Since $`\log_2(q-1)\ge t-1`$ and $t\ll\ln j$,

~~~math
  h_0\le H_1\le
     \frac{j+O(\ln j)}{t-1}\big((t+2)D+O(b/j)\big)
                         +O(b/\sqrt\ell+S_j/j^4)
          \le jD+O(b/t+S_j/j^4).
~~~

Finally the original pair $U,V$ is eligible at $a=0$, so
$`j d(U,V)-\bar h\ge jD-h_0+2ba/B\ge jD-h_0`$. This proves (12).
