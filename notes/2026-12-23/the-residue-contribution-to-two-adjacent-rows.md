# The residue contribution to two adjacent rows

Let $Q\ge2$, let $p$ be a $2Qm$-bit prime and let $x$ have order greater than $\sqrt p$. Put

~~~math
 B=\sum_{j=0}^{m-1}\{0,x^{Qj}\},\quad S=\ln|B|,\quad
 \sigma=S/m,\quad T=\ln(|B+xB|/|B|).
~~~

In the [one-dilate test](../2026-12-21/one-dilate-of-the-binary-sums-on-a-single-row.md#the-test), the outstanding possibility is that $T$ stays bounded as the word grows, at each fixed $Q$. We give an arithmetic consequence of being close to the dimension bound in this test.

## A gap of almost a factor of two

Assume along any sequence that $m\to\infty$ and

~~~math
               \sigma\le1/90,\qquad T^2\ln(8m)=o(S).
                                                                    \tag{1}
~~~

The rate can tend to zero and $Q$ can vary. The [two-row lift (4)](two-adjacent-binary-rows-at-arbitrary-stride.md#when-a-collision-forces-a-common-number-field) gives a nontorsion unit $\alpha$ at $x$, with $\theta=\alpha^Q$ generating the same field of degree $d\le10T$. Write

~~~math
       L=\mathbb Z[\theta],\quad
       M=[L+\alpha L:L],\qquad
       P=\sum_\tau\ln(1+|\tau\alpha|)\ge d\ln2,\qquad D=d\ln(8m).
~~~

Here $\tau$ runs through the embeddings. For **every** integer $1\le r\le m/2$,

~~~math
 \boxed{\displaystyle
 T\ge P+\ln\min(M,r+1)
       -\left(1+O(d/S)\right)\frac{r S}{m-r+1}
       -O(dD/S).}                                                   \tag{2}
~~~

In particular, if the two orders are different, $M\ge2$ and

~~~math
                  T\ge d\ln2+\ln2-\sigma-o(1).
~~~

Thus throughout (1), for sufficiently large $m$,

~~~math
  |B+xB|\le1.9\cdot 2^d |B|\qquad\Longrightarrow\qquad
               \mathbb Z[\alpha]=\mathbb Z[\alpha^Q].
~~~

Indeed $2e^{-1/90}>1.9$, and $M=1$ forces $\alpha\in L$. In the other direction equality of the orders only removes the residue contribution. We have no matching upper bound for the binary support in this case.

If $\sigma\to0$ and $T-d\ln2$ stays bounded above, (2) implies $M$ stays bounded and

~~~math
            T\ge P+\ln M-o(1),\qquad
   \ln[\mathbb Z[\alpha]:\mathbb Z[\alpha^Q]]
                        \le (Q-1)(T-P+o(1)).                         \tag{3}
~~~

To see boundedness, first use any fixed $r$ with $\ln(r+1)$ larger than the upper bound by at least one. Use this same $r$ again to obtain the first inequality. For the second, adjoin $\alpha^jL$ in order for $j=1,\ldots,Q-1$. Each successive index is at most $M$ since the preceding sum contains $\alpha^{j-1}L$. The final sum is $\mathbb Z[\alpha]$.

## A bound for every choice of positions

The full binary partition up to length $2Qm$ lifts at $\alpha$. Indeed $S\ge\ln(m+1)$ by successive addition in the prime cycle, so $`T<S`$ eventually. The doubling cost $`\kappa=\ln(|B+B|/|B|)`$ is at most $2T$ by symmetry up to translation and the triangle inequality. Hence the first case of the two-row lift applies. In particular the binary sums at $\theta$ of length $m$, denoted by $B'$, and $B'+\alpha B'$ have exactly the counts used in $S,T$. With $H=\ln M(\theta)$ denoting log Mahler measure, the same lift gives $mH\le S+106T$, hence $`H<1/50`$ eventually. The [volume bound (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) implies $mH\le S$.

Use the additive group

~~~math
              G=L/(L\cap\alpha^{-1} L)
~~~

of size $M$, by multiplication by $\alpha$ modulo $L$. The denominator is an ideal of $L$, and $\theta$ acts invertibly on $G$. For any nonempty set $I\subseteq[0,m)$ of integer positions write

~~~math
         R(I)=\left|\sum_{i\in I}\{0,\theta^i\}\pmod{L\cap\alpha^{-1}L}\right|,
           \qquad e(I)=\frac{|I| S}{m-\max I}.
~~~

We prove

~~~math
      T\ge P+\ln R(I)-(1+O(d/S)) e(I)-O(dD/S).                      \tag{4}
~~~

Choose the lexicographically first word for each member of $B'$ and sample these representatives uniformly. Write the entropy $S$ as the sum of the conditional entropies of their bits given all earlier bits. For any set of erased positions the projection to the remaining positions is determined by the remaining partial sum. Indeed an earlier representation there would improve the original representative. Thus the log number of distinct sums off the erased positions is at least the sum of the conditional entropies at retained positions.

Over the $m-\max I$ translates $I+j$ starting with $j=0$, each position is erased at most $`|I|`$ times. Consequently some translate leaves a set $E$ of sums on the complement with $`\ln|E|\ge S-e(I)`$. The number of residue values on the translate is still $R(I)$. Take an independent uniform point from $E$ and a uniform choice among one representative for each of these values on the translate. Their sum $X$ is supported on $B'$ and satisfies

~~~math
         -\ln\max_z\Pr(X=z)\ge S-e(I),\qquad
          \mathsf H(X\bmod\alpha^{-1}L)\ge\ln R(I).
~~~

The first follows by conditioning on the representative, the second by conditioning on the point of $E$.

Apply the [Gaussian estimate with residue terms (6)](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#the-number-field-estimate) at length $m$, with dilate $\alpha$, height $h=H/Q$ and parameters

~~~math
                J=\lfloor S/(4(h+d))\rfloor,\qquad
                T_{\rm Gauss}=\exp(S/(4d)).
~~~

We have $S\le mH+D$ by the box bound there. Thus $`Jh+d\ln T_{\rm Gauss}+4D\le mH`$ for large $m$, since $dD=o(S)$. The entropy deficit in that estimate is at most $D+e(I)$ and $`1/J+1/\ln T_{\rm Gauss}\ll d/S`$. Subtracting $S$ gives (4).

For $I=[0,r)$ the residue count grows by at least one per step until it fills $G$. Indeed if the counts at lengths $i$ and $i+1$ agree, the earlier set equals the new one. The new one also contains the $\theta$ multiple of the earlier set and its translate by one. Thus the earlier set is invariant under $\theta$ and translation by one, hence by all powers of $\theta$. They generate $G$. This proves (2).

## Detecting a long period in one quotient

Let $l=\lfloor m/2\rfloor$. Take a largest subset of the first $l$ positions whose binary sums are distinct in $G$, of size $k$. By (4),

~~~math
             T-P\ge (\ln2-2\sigma-o(1))k-o(1).
~~~

For $k=0$ use $X$ uniform on $B'$ directly in the proof, with zero erasure cost. In that case $M=1$. Otherwise every power in these $l$ positions is a signed sum on the chosen positions, since adjoining it would give a collision. Thus if $a$ is the period of $1$ under multiplication by $\theta$ in $G$, and $b$ is the least number of additive generators of $G$, we have

~~~math
       \min(a,l)\le 3^k,\qquad b\le k .
~~~

For the second bound $l\ge d$ eventually, so the listed powers generate the group. Consequently bounded excess $T-d\ln2$ forces **bounded period and bounded generator count**, even at fixed positive $\sigma\le1/90$. In particular $M$ then divides $`|N_{F/\mathbb Q}(\theta^a-1)|`$ for a bounded $a$, where $F=\mathbb Q(\theta)$, since $(\theta^a-1)L\subseteq L\cap\alpha^{-1}L$.

These restrictions still allow a bounded $T$ at fixed stride. Proving divergence for even one fixed stride in the [restricted size range](two-adjacent-binary-rows-at-arbitrary-stride.md#lower-bounds-in-the-prime-cycle) remains open.
