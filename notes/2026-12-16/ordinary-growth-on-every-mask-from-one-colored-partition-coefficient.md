# Ordinary growth on every mask from one colored partition coefficient

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$. For a nonempty finite set of exponents $E$ let $S(E)$ be the ordinary subset sums of $x^i$ for $i\in E$. Write $Y_m=|S([0,m))|$ for integer widths, $k_m=\lceil\log_2 Y_m\rceil$, and $k_0=0$. Write $A$ for the coefficient at $q^{n^2}$ of $\prod_{m\ge1}(1-q^m)^{-24(k_m-k_{m-1})}$. All unmarked logarithms are natural.

Put $v=(\ln\ln n/\ln n)^3$. At **every** sufficiently large prime and every order at least $n$, every nonempty set $E$ in an interval of length at most $n/(200v\ln(1/v))$ satisfies
~~~math
                  \frac{\ln |S(E)|}{|E|}\ge (9/4-o(1))v.                       \tag{1}
~~~
The error is uniform over these choices. An interval of this length may contain repeated powers. We count the positions as distinct optional digits.

The coefficient $A$ alone preserves the lower-bound constant $9/4$ on all masks of width $n$ and through any width $o(n/(\sqrt v\ln(1/v)))$. A norm comparison extends this to $n/(4v^{2/3})$. Projecting the wider word at a logarithmic lattice slope gives the length in (1). At the original width the earlier arbitrary-mask inverse bound already implies the same constant by Louboutin's degree bound. The new conclusions include the longer interval and the implications of one finite coefficient for simultaneous expansion of arbitrary blocks. Earlier results give stronger rates in some order ranges. [Earlier arbitrary-mask inverse bound, (2)](../2026-12-15/cusp-orders-and-ordinary-sums-after-arbitrary-erasures.md) · [Erasure estimates at subpower orders](binary-entropy-after-arbitrary-erasures-at-subpower-orders.md) · [Partition coefficient and uniform lower bound, (2)](a-partition-coefficient-at-the-square-of-the-binary-width.md)

## How a single mask bounds the partition coefficient

Let $D\ge1$ be an interval length, and let $b$ be the minimum of $\log_2 |S(E)|/|E|$ over all nonempty masks inside it. Translation multiplies the powers by a common nonzero scalar. For each $m\ge1$ the translates of a minimizing mask clipped to $[0,m)$ cover each position exactly $|E|$ times, using at most $m+D-1$ translates. The lexicographically least word for each endpoint restricts to the least word for its partial sum on any subset, since a replacement there preserves its endpoint. Apply the entropy chain rule to the uniform distribution on these words. The sum of the entropies on the clips is at least $|E|$ times the joint entropy: on each clip, conditioning on all earlier coordinates only reduces the conditional entropies. Each clip has entropy at most $\ln |S(E)|$. Hence
~~~math
       \log_2Y_m\le b(m+D-1),\qquad
       k_{\lfloor z\rfloor}\le bz+\min(z,J)\quad(z\ge0),\qquad
       J=\lceil bD\rceil+1.                                                \tag{2}
~~~
The second estimate also uses $k_m\le m$. [Translated fractional cover for geometric powers](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

Set $K(s)=-\ln(1-e^{-s})$. For any $t>0$, positivity of coefficients and integration of the cumulative count in (2) give
~~~math
 \ln A\le n^2t+\frac{4\pi^2 b}{t}
           +24\int_0^J K(tz)\,dz .                                        \tag{3}
~~~
Here $\int_0^\infty K(u)\,du=\pi^2/6$. When $Jt\le 2\pi+2$ the last integral is $O(J(1+\ln^+(1/(Jt))))$, where $\ln^+u=\max(0,\ln u)$. For $D=n$, take $t=2\pi\sqrt b/n$. Since $b\ge1/n$, (3) yields
~~~math
              \ln A\le4\pi n\sqrt b+O(nb(1+\ln(1/b)))\quad(b\to0).        \tag{4}
~~~
Thus the same leading upper constant holds with the smallest per-site rate of any mask in the original word.

For the longer coefficient comparison let $b_0=9v/(4\ln2)$ and take $t=2\pi\sqrt{b_0}/n$. The known all-prime lower bound is $(4\pi-o(1))n\sqrt{b_0}$. It suffices to consider $b\le b_0$. If $n\le D=o(n/(\sqrt v\ln(1/v)))$ then $J\le b_0D+2$ and the integral in (3) is $o(n\sqrt v)$ uniformly: bound its endpoint by $b_0D+2$, whose product with $t$ tends to zero and is at least a constant times $v^{3/2}$. Comparing (3) with the lower bound yields $b\ge(1-o(1))b_0$.

## Extending the interval by lifting a longer ordinary word

First take $D=\lfloor n/(4v^{2/3})\rfloor$. Write $\gamma=(\ln2)b$. Assume $\gamma\le(9/4)v$. Estimate (2) gives the full original rate $g=(\ln Y_n)/n\le(1+D/n)\gamma\le(9/16+o(1))v^{1/3}$. The measured inverse theorem gives a nontorsion unit with monic irreducible polynomial $P$ vanishing at $x$ modulo $p$. Its degree $d$ and log measure $H$ satisfy
~~~math
 H+\frac dn\bigl(\ln(1/g)-\ln\ln(1/g)-O(1)\bigr)\le g+O(g^3).
~~~
In particular $H=o(1)$, $d\le n$, and $d\ln n\le(9/16+o(1))n$ since $\ln(1/g)\ge(1-o(1))\ln\ln n$. Louboutin's bound gives $H\ge(9/4-o(1))v$. Bounded degrees cannot have positive measures tending to one because the coefficient bounds then give a finite list. [Measured inverse, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Degree bound used in the partition estimate](a-partition-coefficient-at-the-square-of-the-binary-width.md#the-uniform-lower-bound-in-the-cyclic-group)

Put $Q=\ln p$ and $m=\lfloor Q/(10H)\rfloor$. Then $\ln m\le(1+o(1))\ln n$ and
~~~math
 d\ln m +mH\le (9/16+(\ln2)/10+o(1))n<Q.
~~~
Every signed word of width $m$ nonzero at a complex root $\alpha$ of $P$ has absolute field norm at most $m^d e^{mH}<p$. A modular zero would force $p$ to divide this nonzero norm. Thus reduction preserves every equality of ordinary words through width $m$. The native bound gives $\ln Y_m\ge m(1-e^{-2H})/2=(1-o(1))mH$. By (2) this is at most $(m+D)\gamma$. Now $\gamma D/Q=O(v^{1/3})=o(1)$ and $mH\sim Q/10$. Subtracting the term $D\gamma=o(mH)$ gives $\gamma\ge(1-o(1))H$ and proves the lower bound at this length. [Norm argument and native atom inequality](../2026-12-15/the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#locating-the-first-new-collision)

## Projecting the wider word

Now take $D=\lfloor n/(200v\ln(1/v))\rfloor$ and fix a minimizing mask. Write $Q=\ln p$ and $w=2\ln(1/v)$. It again suffices to consider $\gamma\le(9/4)v$. By (2), for $D\le t\le 2D$ the ordinary width-$t$ word has
~~~math
                         \ln Y_t\le 3D\gamma.                                 \tag{5}
~~~
Here we use a slope cutoff on the actual width-$t$ lattice of coefficient vectors vanishing at $x$. Let $V_t$ be the real span of a primitive sublattice minimizing log covolume minus $w$ times its rank, taking largest rank in a tie. Put $b_*=\lfloor Q/w\rfloor$. The rational space $V_t$ has codimension at most $b_*$ by the integral determinant bound: each slope in the complementary projected lattice is greater than $w$ and the product of its determinant with the integer low-lattice determinant is $p$. Padding at either end preserves the low spaces. These facts and the estimates for the projection and covering used below are independent of the ratio $t/Q$. [Slope, projection and covering estimates](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Suppose $V_t$ has full dimension for some $D\le t\le D+b_*+1\le2D$. The dual of the rescaled relation lattice $e^{-w}L_t$ then has every sublattice of covolume at least one. Its covering estimate bounds the peak of the ordinary $M$-digit endpoint for this $t$ by
~~~math
                    p^{-1}\exp\bigl(2t\sqrt{2A_0e^w/M}\bigr)
~~~
for an absolute $A_0$. Take the least power of two $M=2^j$ above $C e^w(D/Q)^2$, with $C$ a sufficiently large absolute constant. The peak would be at most $p^{-3/4}$. But $j\le(4+o(1))\ln(1/v)/\ln 2$ since $D/Q=O(1/v)$. The digit box is a sum of $j$ dilates of the binary support at this width. By (5) its cardinality has logarithm at most
~~~math
             j\ln Y_t\le(27/(200\ln2)+o(1))n < (3/4)Q .
~~~
This contradicts the peak bound. Thus all these codimensions are positive.

Since $t>b_*$ throughout this interval, the spaces are nonzero. The inclusions of $V_t$ and its shift in $V_{t+1}$ give weakly decreasing codimension, with equality at two adjacent widths. At that pair the earlier space consists of the multiples of one primitive polynomial $G$ of degree at most $b_*$, and $G(x)=0$. Indeed a polynomial space growing by just one upon adjoining its shift is a polynomial times an interval of monomials. The primitive integer points in this space evaluate to zero since the determinant of its low lattice is strictly below $p$. At this same cutoff, on any $s$ sites of the original $D$ positions the words of each modular fiber assume at most $\exp(s\epsilon)$ distinct values modulo $G$, with $\epsilon=O((1+w)e^{-2w})=o(v)$. For this last bound apply the cutoff to the lattice on the $s$ sites and pad into the larger interval. Its low space maps into $V_t$. Projected points in a fiber lie in a ball of radius $\sqrt s/2$ in a translate of its complementary lattice, whose nonzero sublattices have log determinant greater than $w$ times rank. The shifted Gaussian bound gives the stated cost with $s$ in the exponent. [Restriction of the projection to selected sites](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

At width $D$ there are $2^D$ words and at most $Y_D e^{D\epsilon}<2^D$ values modulo $G$. A nonzero signed difference is therefore divisible by $G$. Its leading and lowest nonzero coefficients are units. An irreducible factor $P$ of $G$ marked at $x\ne0$ can consequently be normalized to be monic with constant term of absolute value one. For a complex root $\alpha$ the full $D$-bit native word has log support at most $2D\gamma+D\epsilon=o(n)$. A cyclotomic $\alpha$ would have order at least the order of $x$, hence at least $n$. The uniform lower bound for a prefix of primitive roots of unity applied to its first $\lfloor n/A_1\rfloor$ bits, for an absolute $A_1$, then gives log support $\gg n$. Thus $P$ is nontorsion. [Cyclotomic prefix entropy](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Write $H=\ln M(P)$. The native lower bound $\ln Y_m(\alpha)\ge m(1-e^{-2H})/2$ at $m=D$ gives $H=O(v)$. Its application to all $m$, followed by translated covering at $\alpha$ and $m\to\infty$, gives native log support at least $|E|(1-e^{-2H})/2$ on the minimizing mask. The modular projection bound there loses at most $|E|\epsilon$. Since $\deg P\le b_*<n$, Louboutin's bound again gives $H\ge(9/4-o(1))v$. Hence $\gamma\ge(1-e^{-2H})/2-\epsilon\ge(9/4-o(1))v$. This proves (1).

## Longer masks on almost all primes

On a single set of primes of relative natural density one, every eligible multiplier satisfies $Y_M=p$ by $M=(4/9+o(1))(\ln p)/v$. The exceptional primes in each dyad $(X,2X]$ number at most $X^{o(1)}$ by the interlaced-power mixing theorem. The change from the triple logarithms written there in terms of $\ln p$ to $v$ costs a relative $o(1)$. Applying the first estimate of (2) directly gives, for any interval length $D$ and every nonempty mask inside it,
~~~math
          \frac{\ln |S(E)|}{|E|}\ge
          \frac{\ln p}{D+(4/9+o(1))(\ln p)/v}.
~~~
In particular (1) then holds out to every $D=o(n/v)$. At $D$ comparable to $n/v$ a uniform claim with coefficient $9/4$ eventually encounters the group-size bound: the full mask has at most $p$ sums, so $D\ge(4\ln2/9+\epsilon)n/v$ rules out that coefficient for every fixed $\epsilon>0$. [Interlacing and pointwise mixing at the stated width](interlacing-powers-for-pointwise-mixing-of-ordinary-binary-sums.md)

## Rigidity at the upper constant for a slow multiplier

Consider a sequence of marks with $h=k_n/n\to0$. Put $W=n/\sqrt h$ and $Q_0=n\sqrt h$. Then
~~~math
 \frac{\ln A}{4\pi Q_0}\to1
 \quad\Longleftrightarrow\quad
 \inf_{\varnothing\ne E\subset[0,CW)}
       \frac{\log_2 |S(E)|}{h|E|}\ge1-o(1)\quad\text{for every fixed }C>0.       \tag{6}
~~~
The infimum uses integer positions. The equivalence is deterministic.

For the forward direction choose $t=2\pi/W$. Concatenating $n$-blocks gives $k_m\le\lceil m/n\rceil k_n$. At real $z\ge0$ the envelope
~~~math
        B(z)=hz+\min(z,k_n)
~~~
dominates $k_{\lfloor z\rfloor}$. Its first term and $n^2t$ contribute exactly $4\pi Q_0$ to (3)'s integral bound. The remaining contribution is $O(k_n(1+\ln(1/h)))=o(Q_0)$. Thus near equality implies
~~~math
  \int_0^\infty \bigl(B(z)-k_{\lfloor z\rfloor}\bigr)
               \frac{t}{e^{tz}-1}\,dz=o(Q_0).
~~~
It follows that $k_{\lfloor uW\rfloor}/Q_0\to u$ locally uniformly for $u>0$. Indeed the upper error is at most $k_n/Q_0=\sqrt h$. A deficit $\epsilon Q_0$ at $uW$ persists with size at least $\epsilon Q_0/2$ throughout the preceding interval of length $\epsilon W/2$, by monotonicity and $hW=Q_0$. On compact positive $u$-intervals this contradicts the integral estimate. Shrinking $\epsilon$ if necessary keeps the interval positive. Apply the first bound of (2) at $m=\lfloor TW\rfloor$ to each mask in $[0,CW)$. The ratio on the right of (6) has lower limit at least $T/(T+C)$ for every fixed $T>0$. Taking $T\to\infty$ proves the forward assertion.

Conversely, choose $T/W\to\infty$ sufficiently slowly by diagonalizing the full-interval masks in (6). All integer intervals $[0,m)$ through $T$ obey $k_m\ge b' m$ with $b'=(1-o(1))h$. The $j$th available partition size is at most $Lj$ for $j\le\lfloor T/L\rfloor$, where $L=\lceil1/b'\rceil$. Put $s=\lfloor n^2/L\rfloor$. Since $k_n\ge1$, $Q_0\ge\sqrt n$ and $\sqrt s\sim Q_0$. Also $(T/L)/\sqrt s\to\infty$. The bounded 24-colored partition comparison yields $\ln A\ge(4\pi-o(1))Q_0$, including the $O(\ln n)$ loss for passing to one coefficient. The envelope upper estimate gives the reverse inequality. [Bounded partition comparison](a-partition-coefficient-at-the-square-of-the-binary-width.md#a-finite-comparison-with-ordinary-colored-partitions)

For eligible orders the all-prime coefficient lower bound and the ordinary upper bound give $k_n\to\infty$. Thus $\ln |S([0,n))|=(1-o(1))k_n\ln2$ on a slow sequence. Let $S=S([0,n))$ as a set of field elements. At every such sequence satisfying (6), for every fixed $C>0$ and **all** nonempty choices of integer block indices $J\subset[0,C/\sqrt h)$,
~~~math
         \ln\left|\sum_{j\in J}x^{nj}S\right|
                 =(1-o(1))|J|\ln |S| .                                    \tag{7}
~~~
Indeed these are exactly the subset sums on the union of the selected $n$-blocks, all inside $[0,(C+1)W)$. Apply (6) and bound the sumset size above by $|S|^{|J|}$. In particular even two blocks chosen after inspecting the multiplier must have nearly maximal combined log support. A uniform strict loss on a single selected collection of blocks at each slow multiplier in the high-order criterion would exclude the required near-equalities. Such a loss and the uniform positive growth exponent remain open. [Multiplicity at one exact order under failure](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order)
