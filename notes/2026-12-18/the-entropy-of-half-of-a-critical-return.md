# The entropy of half of a critical return

Fix $N$ steps $g_i$ in a finite abelian group $G$. The application takes $G=\mathbb F_p$ additively and $g_i=x^i$ for $0\le i<N$. Write

~~~math
    S(v)=\sum_i v_i g_i,\qquad
    Z(z)=\sum_{v:\,S(v)=0}z^{|v|},\qquad v\in\{0,1,-1\}^N,
~~~

where $|v|$ counts the nonzero positions. All logarithms are natural. Suppose along a sequence that

~~~math
  a\to0,\quad M=aN\to\infty,\quad z_0=a/2,\quad
  \ln Z(z_0)=o(M).
~~~

Let $\mathcal F$ be any family of distinct returning signed words of the same weight $k$ such that

~~~math
              k\sim M,\qquad |\mathcal F|z_0^k\ge e^{-o(M)}.           \tag{1}
~~~

For example in the [small critical value case](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#small-critical-value-selects-the-weight-and-controls-multiplicities) take $\delta\to0$ sufficiently slowly and choose just one of the indicated signings on each support. The assumptions also hold after conditioning on any subfamily of relative size $e^{-o(M)}$.

Choose $V$ uniformly from $\mathcal F$ and keep exactly $l=\lfloor k/2\rfloor$ of its terms uniformly at random, retaining their signs. Write $U$ for the kept word, $W=V-U$, and $Y=S(U)=-S(W)$. Write $\mathsf H$ for Shannon entropy, $D$ for relative entropy, and $\nu_j$ for the uniform law on **all** signed words with exactly $j$ terms on the $N$ sites.

## The two halves

**Theorem.** For every fixed real $r>1$,

~~~math
       \sum_y\Pr(Y=y)^r
             \le \exp\left(-rk\ln(2-1/r)+o(M)\right).                \tag{2}
~~~

The two marginals and their common reading satisfy

~~~math
 \boxed{\displaystyle
    D(\mathcal L(U)\Vert\nu_l)+D(\mathcal L(W)\Vert\nu_{k-l})=o(M),
                 \qquad \mathsf H(Y)=M+o(M).}                         \tag{3}
~~~

Also the conditional mutual information $\mathsf I(U;W\mid Y)$ is $o(M)$. Thus the common sum accounts for all the information shared by the halves up to $o(M)$. No upper bound on $|G|$ is used.

There is an exponential version of the marginal assertion. If a test on signed $l$-term words has probability at most $e^{-\epsilon M}$ under $\nu_l$ for fixed $\epsilon>0$, it has probability at most $e^{-c_\epsilon M}$ under $U$, for all sufficiently large indices. The analogous assertion holds for $W$, and for any further uniform thinning of either half to a prescribed smaller weight.

## Proof of the reading estimate

Use normalized measure on the character group and counting measure on $G$. Define

~~~math
   F_z(\chi)=\prod_{i=0}^{N-1}(1+2z\Re\chi(g_i)),\qquad
   w_z(y)=\sum_{v:\,S(v)=y}z^{|v|}.
~~~

Then $w_z$ is the Fourier transform of $F_z$, with $w_z(0)=Z(z)$ and $w_z(y)=w_z(-y)$. The pair $U,W$ recovers the input word and the choice of retained sites. Dropping disjointness and the individual weight restrictions gives

~~~math
        \Pr(Y=y)\le
           \frac{w_z(y)^2}{\binom{k}{l}|\mathcal F|z^k}.               \tag{4}
~~~

Take $q=2r/(2r-1)$ and $z=z_0/q$. The factors are positive eventually. Taylor expansion of their logarithms, uniformly for $\Re\chi(g_i)\in[-1,1]$, gives

~~~math
   F_z(\chi)^q\le e^{O_r(Na^2)} F_{z_0}(\chi),\qquad
   \sum_y w_z(y)^{2r}
          \le\left(\int F_z^q\right)^{2r-1}\le e^{o(M)} .
~~~

Here $Na^2=o(M)$. The middle inequality is Hausdorff–Young. For completeness normalize a function $f$ on the character group and a function $h$ on $G$ to have $q$-norm one. In the bilinear Fourier pairing replace each value $b$ of either function by its phase times $|b|^{q(1-s/2)}$, keeping zero values zero. The pairing is analytic and bounded on the strip $0\le\Re s\le1$. On the left boundary its modulus is at most one by the two $L^1$ norms, and on the right by Parseval and the two $L^2$ norms. The same bound holds inside by the maximum principle, multiplying by $e^{\eta(s^2-1)}$ on expanding rectangles and then sending $\eta\downarrow0$. At $s=2-2/q$ this is the original pairing. Duality proves the claimed norm bound.

Now $\binom{k}{l}=2^ke^{o(M)}$. Using (1) in (4) gives (2) since $2/q=2-1/r$. The same moment bound also holds for independent fair retention of each term, replacing the binomial coefficient by $2^k$.

For every fixed $\epsilon>0$, choose $r>1$ sufficiently close to one that $r\ln(2-1/r)>(r-1)(1-\epsilon/2)$. Writing $p_Y(y)=\Pr(Y=y)$, equation (2) implies

~~~math
   \Pr\{p_Y(Y)>e^{-(1-\epsilon)M}\}
                            \le e^{-c_\epsilon M}.                    \tag{5}
~~~

Indeed on the indicated set bound each mass $p$ by $p^r e^{(r-1)(1-\epsilon)M}$. In particular $\mathsf H(Y)\ge M-o(M)$.

## Entropy accounting and exponential transfer

The pair entropy is $\ln|\mathcal F|+\ln\binom{k}{l}$. Therefore the exact identity

~~~math
 \begin{aligned}
 &D(\mathcal L(U)\Vert\nu_l)+D(\mathcal L(W)\Vert\nu_{k-l})
       +\mathsf H(Y)+\mathsf I(U;W\mid Y)
 \\ &\qquad=\ln\left(\binom Nl\binom N{k-l}2^k\right)
                   -\ln|\mathcal F|-\ln\binom kl
 \\ &\qquad=\ln\left(\binom Nk 2^k/|\mathcal F|\right)
                              +O(k^2/N)
            =M+o(M)
 \end{aligned}                                                        \tag{6}
~~~

uses $\mathsf I(U;W)=\mathsf H(Y)+\mathsf I(U;W\mid Y)$ since $Y$ is a function of either half. The error is the negative log probability that two independent uniform masks of the indicated sizes are disjoint. In the last step use $|\mathcal F|z_0^k=e^{o(M)}$ from both assumptions and
$\ln\binom Nk=k\ln(N/k)+k+o(M)$. Nonnegativity and (5) now prove (3).

For the exponential assertion, let $A$ be a set of $l$-term words with $\nu_l(A)\le e^{-\epsilon M}$. If $p=\Pr(U\in A)>0$, the conditioned pair is uniform on a fraction $p$ of all the allowed pairs. Its joint entropy is lower by $\ln(1/p)$. Under this conditioning the left side of (6) is therefore $M+o(M)+\ln(1/p)$, with its first term at least $\epsilon M$. If $p=e^{-o(M)}$ along a subsequence, (5) continues to hold with a vanishing loss in the exponent and the conditional point masses increase by at most $1/p$. This forces conditional reading entropy at least $M-o(M)$, a contradiction.

More quantitatively, for $0<\epsilon<1$ take the exception in (5) with parameter $\epsilon/4$. If $p\ge e^{-c M}$ for $c<\min(c_{\epsilon/4}/2,\epsilon/8)$, the conditional entropy is at least $(1-\epsilon/4-c-o(1))M$, contradicting (6). Interchange the halves for $W$. A further uniform thinning sends the uniform marginal to the uniform law at the new weight. If a test there has probability at most $e^{-\epsilon M}$, then by Markov the set of original halves on which its conditional probability exceeds $e^{-\epsilon M/2}$ has uniform probability at most $e^{-\epsilon M/2}$. Apply the just proved assertion to this set.

## A half becomes dissociated after few deletions

A set of sites is dissociated if its binary subset sums are all distinct. For every fixed $\epsilon>0$, except with probability $e^{-c_\epsilon M}$, the support of $U$ contains **no signed relation of any orientation** using at least $\epsilon M$ sites. Indeed, for a uniform $l$-mask the probability of containing any fixed set of size $t\le l$ is

~~~math
     \frac{(l)_t}{(N)_t}
        \le (l/N)^t e^{-t(t-1)/(2l)+O(l^2/N)}
        \le z_0^t e^{-t(t-1)/(2l)+o(M)} .
~~~

Here $(l)_t$ is a falling factorial. We used $l/N=(1+o(1))z_0$ and $l^2/N=o(M)$. Sum this over the signed relations of weight $t\ge\epsilon M$ using $Z(z_0)=e^{o(M)}$, then apply the exponential transfer. A maximal collection of disjoint signed relations on the selected sites has union of size less than $\epsilon M$, since its union with the chosen signs is itself a relation. Deleting that union leaves a dissociated set.

In fact one can exclude all signed readings on at least $\epsilon M$ sites in any prescribed target set of size at most $e^{\epsilon^2 M/4}$. Each target costs at most $Z(z_0)$ in the summation, by nonnegativity of $F_{z_0}$. The same argument applies to $W$.

## Packing the readings of different supports

Suppose $\mathcal F$ contains just one word on each of its supports. Given any symmetric forbidden set $D_0\subseteq G$ containing zero with $|D_0|\le e^{bM}$, where $0\le b<1-\ln2$, one can choose

~~~math
                      \exp((1-\ln2-b-o(1))M)
~~~

different supports and retain on each at least $2^k e^{-o(M)}$ distinct signed half readings. No difference of readings retained on two different supports belongs to $D_0$.

To see the size per support, let $E$ be the support of $V$. Under the full return measure with parameter $z_0$ any $j$ prescribed sites are all occupied with probability at most $(2z_0)^j$ by the target bound. Thus $\mathbb E Z_E(1/2)\le Z(z_0)$ under that measure. Conditioning on $\mathcal F$ costs at most $e^{o(M)}$ by (1). Consequently $Z_E(1/2)\le e^{\epsilon M}$ except on an exponentially small fraction of supports, for each fixed $\epsilon>0$. The sum of squared probabilities for fair independent thinning of the fixed signed word is $2^{-k}Z_E(1/2)$ by taking the difference of two independent selections. Conditioning both selections to have size $l$ costs only $e^{o(M)}$.

Greedily choose supports. If fewer than $\exp((1-\ln2-b-3\epsilon)M)$ have been chosen, the union of forbidden translates of their readings has size at most $e^{(1-2\epsilon)M}$ for large indices. Its probability is exponentially small by (5). We can choose a support satisfying the preceding collision bound on which at least half the half-word selections avoid that union. By Cauchy–Schwarz these give at least $2^k e^{-\epsilon M-o(M)}$ distinct readings, and we may retain all the distinct allowed readings there. The chosen supports cannot be reused with a second disjoint half of the selections if we keep strictly more than half at each step, which the same probability estimate permits. Let $\epsilon$ decrease sufficiently slowly.

For example $D_0$ can contain every reading of weight at most $\lfloor b'M/\ln(1/a)\rfloor$ for any fixed $0<b'<b$. The binomial bound gives log size at most $(b'+o(1))M$.

## A prescribed cut in place of a random half

Let $A,B$ partition the sites with $|A|,|B|\sim N/2$. Write $Z_A$ for the zero partition restricted to $A$, and similarly for $B$. Suppose

~~~math
                    \ln Z_A(2z_0)+\ln Z_B(2z_0)=o(M).                 \tag{7}
~~~

We claim the same reading bound (2) holds for $Y=S(V|_A)$, with $U=V|_A$ and $W=V|_B$. In place of (4) use

~~~math
       \Pr(Y=y)\le
       \frac{w_{A,z}(y)w_{B,z}(-y)}{|\mathcal F| z^k}.
~~~

Here the two factors have the obvious restricted meaning. Take $z=2z_0/q$ with $q=2r/(2r-1)$ and use Cauchy–Schwarz on the $r$-th powers. Each $2r$ moment is $e^{o(M)}$ by the same Hausdorff–Young proof with (7). This gives (2).

Now compare the halves to independent signed letters on their own sites, with probability $a/2$ of either nonzero sign and $1-a$ of zero. The sum of the two relative entropies plus $\mathsf H(Y)+\mathsf I(U;W\mid Y)$ is exactly

~~~math
             -\ln(|\mathcal F|z_0^k)-(N-k)\ln(1-a)=M+o(M).
~~~

Thus (3) holds for these reference laws, and the same conditional proof transfers exponential exceptional probabilities. In particular the two weights concentrate exponentially about $M/2$. Under a reference law the support contains a signed relation of size $\ge\epsilon M$ with exponentially small probability. Indeed condition on its size $l\le(1+\xi)a|A|$, except for an exponentially small binomial tail. Apply the falling factorial estimate with $N$ replaced by $|A|$ and $l/|A|\le(1+\xi)2z_0$, then use (7), taking $\xi$ sufficiently small relative to $\epsilon^2$. This proves the same dissociation conclusion for both prescribed halves.

Hypothesis (7) holds with probability tending to one for a random independent fair partition, since the expectation of each restricted partition at $2z_0$ is $Z(z_0)$. For deterministic arithmetic cuts see the [residue-class argument](primitive-returns-or-complementary-fourier-averages.md#what-all-fixed-strides-force).
