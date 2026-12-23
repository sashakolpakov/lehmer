# Predicting powered readings inside a common stride fiber

One can bound the number of simultaneous strides by the information needed to predict the sum at the **square of the multiplier** inside a single output partition. We give a bound for all masks at once. The argument works in every finite field and uses only coordinate splitting, independence and counting. It does not require a lower bound on the order of the multiplier.

## One word, several multipliers

Let $B$ be a positive integer and $x$ a nonzero element of a finite field. Use independent fair bits $b_0,\ldots,b_{B-1}$. A mask $I\subseteq[0,B)$ sets all bits off $I$ to zero. At a multiplier $y$ let $U_i(y;I)$ be the vector with coordinates

~~~math
         \sum_{a+ij\in I,\ j\ge0} b_{a+ij}y^j
                                  \qquad(0\le a\lt i).
~~~

Put $R_r(I)=(U_i(x;I))_{1\le i\le r}$, writing $R_r$ on the full word. Denote entropy in natural units by $H$, log support by $S$, and let $Y_r=\exp S(R_r)$. We first assume only

~~~math
                           S(R_t)\le\lambda B .                        \tag{1}
~~~

In the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts) one takes $\lambda=(\ln2)/150$.

For $q\ge2$ and $s\ge1$ write $V_{q,s}(I)$ for the joint output

~~~math
      \left(U_i(x^k;I):
          k\mid q,\ k>1,\ 1\le i\le ks,\ \gcd(i,k)=1\right).
~~~

In particular $V_{2,s}$ contains all the odd strides through $2s$ at $x^2$. The ordinary sum at $x^2$ is its first reading.

**Theorem.** If $sq^a\le t$ for positive integers $s,a$, then simultaneously on every mask,

~~~math
    \boxed{\displaystyle
            H(V_{q,s}(I)\mid R_t(I))\le\frac{q\lambda B}{a}.}          \tag{2}
~~~

For $q=2,s=1$ let $E$ be the maximum over masks of the conditional entropy of the ordinary sum at $x^2$ given $R_t(I)$. Then

~~~math
                    E\lfloor\log_2 t\rfloor\le 2\lambda B.            \tag{3}
~~~

Thus any exhibited mask with conditional entropy at least $\epsilon B$ forces $t<2^{1+2\lambda/\epsilon}$. The same conclusion holds if a fixed fraction $\theta$ of the input words lie in fibers where guessing this sum has success probability at most $e^{-\epsilon B}$, with $\epsilon$ replaced by $\theta\epsilon$. Indeed the entropy in such a fiber is at least the negative logarithm of its largest probability.

There is also a summable bound, stronger than (3) at many scales. Set $h=\lfloor\log_2 t\rfloor$ and

~~~math
     e_j=\frac1B\max_I H(V_{2,2^j}(I)\mid R_{2^j}(I)).
~~~

Then

~~~math
                         \boxed{\displaystyle
                \sum_{j=0}^{h-1}e_j\le 2\lambda.}                    \tag{4}
~~~

The maximizers may be chosen separately at every scale. In (4) the target at scale $j$ includes $2^j$ odd strides, all on the same word.

## Splitting and concatenating

Fix integers $q\ge2$ and $r\ge1$. Extend a mask $I$ to a word of length $qB$ by taking all positions $qj+c$ for $j\in I$ and $0\le c<q$. Call the new mask $I'$. In its $q$ residue classes we have independent copies of the original masked word.

The full array $R_{qr}(I')$ determines the $q$ values of $R_r(I)$ on these copies. Indeed stride $qi$ at position residue $qa+c$ reads stride $i$ at residue $a$ in copy $c$. Furthermore, if all copies except copy zero are revealed, subtracting them leaves exactly the joint information of $R_r(I)$ and $V_{q,r}(I)$ on copy zero. To check this take a stride $d\le qr$, put $g=\gcd(q,d)$, $i=d/g$ and $k=q/g$. On positions $qj$ the residue of $qj$ modulo $d$ determines $j$ modulo $i$. On the class $j=a+il$ its weight is

~~~math
                   x^{\lfloor qa/d\rfloor}(x^k)^l .
~~~

The first factor is nonzero. Conversely each $k\mid q$ and $i\le kr$ coprime to $k$ arises from $d=iq/k$. The case $k=1$ is precisely the original list.

Write $H_r(I)=H(R_r(I))$, and similarly $S_r(I)$. The entropy chain rule, conditioning further on the other copies, and independence give

~~~math
         q H_r(I)+H(V_{q,r}(I)\mid R_r(I))
                               \le H_{qr}(I') .
~~~

For the analogous count fix one representative for every value of $R_r$ in the other $q-1$ copies. Those values can be decoded first. The remaining copy then distinguishes every pair of values $(R_r,V_{q,r})$. Thus

~~~math
          (q-1) S_r(I)+S(R_r(I),V_{q,r}(I))
                                \le S_{qr}(I').
~~~

We need upper bounds at the **same original length** $B$. For the full word simply concatenate $q$ consecutive blocks of length $B$. For each stride the array on a translated block is determined by its array before translation. A shift by $l$ relabels residue $a$ by $a+l$ modulo the stride $i$ and multiplies its weight by $x^{\lfloor(a+l)/i\rfloor}$. Hence both measures on the full word of length $qB$ are at most $q$ times their values at length $B$. We obtain

~~~math
   \boxed{\begin{aligned}
     H(V_{q,r}\mid R_r)&\le q\big(H(R_{qr})-H(R_r)\big),
     \\ S(R_r,V_{q,r})-S(R_r)&\le q\big(S(R_{qr})-S(R_r)\big).
   \end{aligned}}                                                     \tag{5}
~~~

All arrays in (5) are on the full original word. The entropy bound on the left remains valid on every mask with the **same** full-word right side. In fact conditioning on the bits outside $I$ can only lower the conditional entropy, and then the known contributions can be subtracted from both arrays. The support ratio is only asserted for the full word.

Apply the first line to $r=s,sq,\ldots,sq^{a-1}$. On any fixed mask each left side dominates $H(V_{q,s}(I)\mid R_t(I))$ since the target grows with $r$ and one can condition on the full list through $t$. The right sides telescope to at most $q\lambda B$. This proves (2). Using $q=2$ and taking the mask maximum **before** summing gives (4).

## The exact sumsets for the square

For the full word and $q=2$ let $\mathcal U$ be the set of $R_r$ values and let $D_u$ be the set of all $V_{2,r}$ values on words realizing $u$. For each odd $i\le2r$ in this target put its component for residue $a$ at residue $2a\bmod i$ and multiply by $x^{\lfloor2a/i\rfloor}$. Write $L$ for this invertible coordinate change across the target. Let $T$ act there by cyclically shifting each residue by one and multiplying by $x$ at the wrap. Then the full count on a word of length $2B$ satisfies

~~~math
        \boxed{\displaystyle
              Y_{2r}(2B)=\sum_{u,v\in\mathcal U}
                                |L D_u+T L D_v|.}                    \tag{6}
~~~

Indeed the even strides give precisely $(u,v)$. The odd strides add the two indicated contributions independently in each fixed pair of fibers.

For the prime range of the fixed cutoff test one has $p>2^{2B}$. For nonempty $A,C$ in any vector space over this field with $|A|,|C|\le 2^B$ one has $|A+C|\ge|A|+|C|-1$. Indeed a uniform linear functional has probability at most $(\binom{|A|}2+\binom{|C|}2)/p<1$ of failing injectivity on either set. For a functional injective on both apply Cauchy–Davenport on the line. Consequently in the test

~~~math
         Y_{2r}^2\ge Y_{2r}(2B)
              \ge 2Y_r\exp S(R_r,V_{2,r})-Y_r^2 .                    \tag{7}
~~~

The first inequality uses concatenation. This makes the average number of distinct powered readings inside a fixed output partition an explicit obstruction.

## Recovering several powers in each row

For $j\ge1$ put

~~~math
                  W_j=(R_r,V_{2,r},\ldots,V_{j,r})
~~~

on a word of length $B$, with $W_1=R_r$. Fix $K\ge2$ and $L=\mathop{\mathrm{lcm}}(1,\ldots,K)$. For **either** $D=H$ or $D=S$ we have

~~~math
      \boxed{\displaystyle
        \sum_{j=2}^K\frac{D(W_j)-D(W_{j-1})}{j}
                            \le D(R_{Lr})-D(R_r).}                    \tag{8}
~~~

In particular the joint increase $D(W_K)-D(R_r)$ is at most $K$ times the right side. This controls the full support of all the extra readings together. Separate estimates on the average sizes of their fibers would allow the large fibers to coincide.

Interlace $L$ independent words of length $B$, putting row $c$ at the positions $Lh+c$, $0\le c<L$. Use $R_{Lr}$ on this word of length $LB$. Given all rows after $c$, we can read $W_{j_c}$ on row $c$ where

~~~math
                j_c=\max\{j\le K:c\lt L/j\}.
~~~

Indeed $R_r$ is supplied by the strides divisible by $L$. For each $2\le k\le j_c$ and $i\le kr$ coprime to $k$, look at stride $d=(L/k)i$. Rows that can contribute to the same residue as row $c$ are congruent to $c$ modulo $\gcd(d,L)=L/k$. Since $c<L/k$, they all come later except for $c$ itself. Subtracting them, the positions $h=a+il$ in row $c$ give weights

~~~math
                        x^{\lfloor(La+c)/d\rfloor}(x^k)^l .
~~~

The $i$ residues $a$ are separated as in the single split. This supplies the required powered readings, including all those requested by divisors of $k$.

For the count, in each row select one representative word per value of $W_{j_c}$. Then all choices are recovered by decoding from the last row to the first. For entropy use the chain rule for the mutual information of the output with the rows, conditioning at each row on the later rows. Each term is at least $H(W_{j_c})$ since this array is determined given the output and those rows, and is independent of the later rows. Thus for either measure we have

~~~math
       L D(R_{Lr})\ge \sum_{c=0}^{L-1}D(W_{j_c})
          =L D(R_r)+\sum_{j=2}^K\frac Lj
                             (D(W_j)-D(W_{j-1})).
~~~

The upper bound again comes from concatenating $L$ words, and the equality counts the $L/j$ rows with $j_c\ge j$. This proves (8).

As in (2), if $sL^a\le t$ the joint conditional entropy of **all** $V_{q,s}(I)$ for $2\le q\le K$ given $R_t(I)$ is at most $K\lambda B/a$ on every mask. Apply (8) at $r=s,sL,\ldots,sL^{a-1}$ and condition on the omitted positions and all the additional original readings. In particular the cost per bit tends to zero for $s\le\sqrt t$ and $K=o(\sqrt{\ln t})$. Here $L\le2^{4K}$ by the [elementary bound on the least common multiple](a-tauberian-jump-for-simultaneous-binary-sums.md#from-a-low-measure-to-one-common-input).

## One scale for many powers

Let $h=\lfloor\log_2 t\rfloor\ge8$ and put $F(j)=H(R_{2^j})+S(R_{2^j})$ for $0\le j\le h$. Choose $j$ maximizing

~~~math
               F(j)-\frac{8\lambda B}{h}j
                  \qquad (\lceil h/2\rceil\le j\le h).
~~~

Since $0\le F\le2\lambda B$ one has $\lceil h/2\rceil\le j\le\lceil h/2\rceil+h/4$. Write $r=2^j$. For every integer $2\le q\le 2^{h-j}$,

~~~math
    F(j+\lceil\log_2 q\rceil)-F(j)
               \le\frac{8\lambda B}{h}\lceil\log_2 q\rceil .
~~~

By (5), for the **same** $r$ all these $q$ satisfy

~~~math
  \begin{aligned}
   \max_I H(V_{q,r}(I)\mid R_r(I))
       &\le \delta_q B,
   \\ \frac1{Y_r}\sum_{u\in\mathcal U}
       |\{V_{q,r}(b):R_r(b)=u\}|
       &\le \exp(\delta_q B),\qquad
   \delta_q=\frac{8\lambda q\lceil\log_2 q\rceil}{h}.
  \end{aligned}                                                      \tag{9}
~~~

In the second line the arrays are on full words and $\mathcal U$ is the range of $R_r$. The two bounds control different choices of random input. The first uses fair bits. The second gives equal weight to every distinct original output.

Take $K\ge2$ with $4K\le h-j$, so $L\le 2^{h-j}$. By (8) and the bound on $F$ the **joint** output $W_K$ satisfies

~~~math
   \boxed{\begin{aligned}
       \max_I H(W_K(I)\mid R_r(I))&\le\delta B,
       \\ Y_r^{-1}\exp S(W_K)&\le\exp(\delta B),
                           \qquad \delta=32\lambda K^2/h.
   \end{aligned}}                                                    \tag{10}
~~~

For any $0<\eta<1$ one can therefore give a list at each original output with at most $\exp(\delta B/\eta)/\eta$ possible joint predictions. The lists contain **every** joint value over all but an $\eta$ fraction of distinct original outputs, and they contain the actual joint value on at least a $1-\eta$ fraction of the binary words. Indeed the second line of (10) counts the average number of distinct joint values in a fiber. By Markov's inequality retain everything on fibers with at most $\exp(\delta B)/\eta$ values. On the exceptional fibers retain just the joint values with conditional probability at least $\exp(-\delta B/\eta)$. The expected negative log conditional probability is at most $\delta B$, giving the second claim.

## A sufficient inequality involving just the square

Use the prime, order and width ranges of the [fixed cutoff test](one-multiplier-and-a-fixed-cutoff-for-every-stride.md#the-finite-counts). A sufficient condition for uniform exponential growth is the following.

> There exists $c>0$ such that for every sufficiently large $B=2^n$, every admissible $p,x$ and every dyadic $r\le B$ with $Y_r^{150}\le 2^B$, some mask $I$ has
>
> $H(U_1(x^2;I)\mid R_r(I))\ge cB/\ln(2r)$.

Indeed if $t$ passes, every smaller dyadic $r$ passes with the same input. Summing these lower bounds in (4) would give $c\sum_{j<h}1/((j+1)\ln2)\le2\lambda$, an absolute bound on $h$ by divergence of the harmonic series. Failure of uniform growth would contradict this by the fixed cutoff theorem.

One may allow the entire target $V_{2,r}$ in place of the single square and replace $c/\ln(2r)$ by **any** fixed positive sequence indexed by $\log_2 r$ whose sum diverges. One may also use the log of the average fiber size in (9) for $q=2$, by the support estimate in (5). The needed divergence remains open.
