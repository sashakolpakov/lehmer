# How much of an ordinary subset-sum set can lie on a modular hyperbola

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$, and $S$ the set of distinct subset sums of $1,x,\ldots,x^{n-1}$. Write $Y=|S|$ and $g=(\log Y)/n$ in natural logarithms. For $a,b\in\mathbb F_p$ and $t\ne0$ put

~~~math
 R_{a,b}(t)=\#\{(z,w)\in S^2:(z-a)(w-b)=t\}.
~~~

For every $\epsilon>0$, outside $O_\epsilon(X^\epsilon)$ primes up to $X$, simultaneously for **all** nonzero multipliers, centers and nonzero product values,

~~~math
             R_{a,b}(t)\ \ll_\epsilon\ \frac{Y}{\log(2+1/g)}.          \tag{1}
~~~

In particular a hyperbola containing a fixed positive fraction of the distinct endpoints forces $Y\ge\exp(cn)$, with $c>0$ depending only on that fraction and on $\epsilon$. A fraction tending to one is unnecessary. The proof uses arithmetic progressions of endpoints and does not assume a doubling bound. There are related bounds for hyperbolas under hypotheses on additive doubling. [Shkredov, Corollary 20](https://arxiv.org/pdf/1905.00291#page=13)

There is a stronger estimate at **every sufficiently large prime** for products on the original power orbit. For $0\le k\le 2n-2$ put $r_k=\min(k+1,2n-1-k)$. Then, uniformly in both centers,

~~~math
            R_{a,b}(\pm x^k)\ll Y\min(1,ng/r_k).                       \tag{2}
~~~

For $n/2\le k\le3n/2-2$ this is $O(gY)$. Thus an overlap of proportion $\theta$ there gives $\log Y\gg\theta n$. No order cutoff is needed. For two fair binary words with the same endpoint law, under **any coupling**, the probability of a prescribed nonzero shifted product is $O_\epsilon(1/\log(2+1/g))$ on the primes in (1). At $t=\pm x^k$ it is $O(\sqrt g)$ for **all** the displayed $k$ at every sufficiently large prime. This includes using a word and its reversal.

## Cutting translation runs into a graph

Work with nonempty proper subsets $A,B\subset\mathbb F_p$ and projectivity $T(z)=c+t/(z-d)$, $t\ne0$. Let $u,v\in\mathbb F_p^\times$, $N=|A|+|B|$, and $D=\partial_u A+\partial_v B$, where $\partial_u A=|A|-|A\cap(A+u)|$. The number $I=|A\cap T(B)|$ counts a hyperbola incidence. A run in $A$ is a maximal string of successive $u$-steps. There are exactly $\partial_u A$ runs because the full translation is one $p$-cycle. Cut them into pieces of at most $L$ vertices, using at most $\partial_u A+|A|/L$ pieces. Do the same with $v$ on $B$ and apply $T$ to its pieces, on the projective line including infinity. Build a bipartite multigraph whose vertices are the two families of pieces. Join two pieces once for each shared point. It has $I$ edges and at most $D+N/L$ vertices.

If $I>8(D+N/L)$, deleting vertices of degree below eight leaves a nonempty subgraph of minimum degree at least eight. A ball of radius $h=\lceil\log_2(2N)\rceil$ in that subgraph must have two independent cycles. Indeed if the ball contained at most one, all its subballs would have at most as many edges as vertices. Counting neighbors of the preceding subball would give $8|B_{j-1}|\le2|B_j|$ at every step, impossible since the full graph has at most $N$ vertices. Here $B_j$ denotes a graph ball.

Replace each piece in this ball by its translation path, identifying the shared points for its edges. One can first glue only the selected edges and then make any other vertex identifications already present. Replacing vertices by trees and gluing at points preserves the cycle rank of the connected graph before extra identifications, and extra identifications cannot decrease it. The retained edges have distinct labels and sources within either color. The resulting graph, with labeled steps given by the translation and the conjugated translation, contains two based fundamental cycles of length at most $C L\log(2N)$. Indeed every vertex is reached from a fixed point of the initial piece through at most $h+1$ pieces, with at most $L$ steps per piece, and one can use a shortest-path tree. Their two words freely generate a rank-two subgroup of the **abstract** free group on the step labels. Reduced paths have reduced labels, since each color moves bijectively. Every run of one letter or its inverse along any reduced path in this graph has length at most $L$, because same-color paths were cut and edges crossing cuts were omitted.

In the coordinate $z=c+u w$ the two generators become

~~~math
           U(w)=w+1,\qquad V_s(w)=\frac{w}{1+sw},\qquad s=uv/t.
~~~

The second identity holds homogeneously, including poles. Both loop words have a common projective fixed point in the prime field.

## Two scales cannot both have these cycles in characteristic zero

For two words just obtained, replace $s$ by an indeterminate $Z$. Each word is a product of the determinant-one matrices for $U,V_Z$ and their inverses. The homogeneous quadratic for a fixed point of a matrix with rows $(a,b),(c,d)$ is $cX^2+(d-a)XY-bY^2$. Form the resultant of the two quadratics, an integer polynomial $F(Z)$. At a scalar matrix the quadratic is zero. At any parameter where the two words fix a common point the resultant vanishes. Conversely, over an algebraically closed field, vanishing implies a common projective fixed point, also when a quadratic is identically zero.

Let $D_L=\operatorname{lcm}(1,\ldots,L)$. For any nonzero algebraic root $s$ of $F$, every archimedean conjugate of $s$ has modulus at most eight and $D_L^2s$ is an algebraic integer. To see this, a place violating either bound gives a faithful action of the subgroup generated by these two loop words. At a complex place with $|s|>8$, use the boundary $|w|=1/2$. Every allowed nonzero $U^j$ sends the closed inner disk to its exterior or boundary, and sends the open inner disk strictly outside; every $V_s^j$ sends the closed exterior strictly inside by $V_s^j(w)=1/(js+1/w)$. A boundary point such as $w=i/2$ is sent strictly to the appropriate side by either first move. At a finite place write $m_v=\min_{1\le |j|\le L}|j|_v=|D_L|_v$. If $|s|_v>m_v^{-2}$, use a radius strictly between $1/(|s|_v m_v)$ and $m_v$, realized in the algebraic closure. Every allowed $U^j$ takes the closed interior strictly outside, and every allowed $V_s^j$ takes the closed exterior strictly inside. Applying the moves to a boundary point shows that every nonempty reduced path word with runs bounded by $L$ is nonidentity in either case. In particular every nontrivial reduced product of the two fundamental loops is nonidentity. They cannot have a common fixed point since the stabilizer of a point is conjugate to the solvable affine group. This also proves $F$ is a nonzero polynomial, by choosing any real parameter greater than eight.

Repeat the graph construction replacing the two translations by $K u,K v$, where $K=4D_L$ is nonzero mod $p$. The boundaries increase by at most a factor $K$, by the triangle inequality for symmetric differences. A second excess of edges therefore yields a second loop pair with polynomial $G$ and parameter $K^2s$. The two polynomials $F(Z)$ and $G(K^2Z)$ have **no common nonzero algebraic root**. A common root would make $D_L^2s$ a nonzero algebraic integer with every conjugate of modulus at most $8/16$. Its norm would be a nonzero integer of absolute value less than one.

## Uniform reduction over the primes

Fix a dyad $X<p\le2X$ and $0<\epsilon<1$. Use all four-word lists of lengths at most $c_\epsilon\log X$ and all integers $1\le L\le c_\epsilon\log X$. Strip all initial powers of $Z$ from each nonzero polynomial $F(Z),G(K^2Z)$. Delete the prime divisors of every **nonzero integer** resultant of the resulting two polynomials. Lists not obtained from graphs need no other treatment. For actual double witnesses the preceding argument proves this resultant is nonzero. A constant polynomial is allowed, with its usual resultant against a positive-degree polynomial. To cover the case in which both are constants, also delete prime divisors of the nonzero constant terms of the stripped polynomials. These extra deletions have the same cost.

The determinant-one matrices of words of length $m$ have polynomial entries of degree at most $m$ and coefficient one-norm at most $2^m$. The fixed-point resultants consequently have degree $O(m)$ and coefficient log one-norm $O(m+1)$, by the four-row Sylvester determinant. Substitution of $K^2Z$ increases the latter bound to $O((m+1)(1+\log K))$. Finally the two-polynomial resultant has log absolute value $O((m+1)^2(1+\log K+\log(m+2)))$. Here $\log K=O(L+1)$ by Chebyshev's bound for $\log D_L$. There are $O(\log X)\,4^{4c_\epsilon\log X+O(1)}$ lists with their choices of $L$. Taking $c_\epsilon$ small enough costs $O_\epsilon(X^\epsilon)$ primes on this dyad and in the sum over earlier dyads. The same choice ensures $K<p$.

At every retained prime, for any movements and centers as above, this proves

~~~math
 I\le 8(K D+N/L)\qquad
  \left(1\le L\le c'_\epsilon\frac{\log p}{\log(2N)}\right).           \tag{3}
~~~

Otherwise both scales have the excess of edges. Their word lengths fit the sieve after the absolute graph constant is absorbed into $c'_\epsilon$. The nonzero modular parameter $s$ would be a common root of the stripped polynomials and the prime would have been deleted.

For the calibrated product $t=\pm uv$ there is a version requiring no deletion and having $K=2$. Cut runs under $2u,2v$. The resulting parameter is $\pm4$, and the generators are conjugate to $z\mapsto z+2$ and $z\mapsto z/(1\pm2z)$. These generate a free group in characteristic zero, so the two fundamental loops cannot share a fixed point there. The integral fixed-point resultant is nonzero and has absolute value at most $36\,3^{4m}$, for maximum word length $m$, from the matrix row-sum bound and Hadamard's inequality. It cannot vanish modulo $p$ for $m\le c\log p$. The same graph argument at this single scale, with $L$ of order $\log p/\log(2N)$, gives at every sufficiently large prime

~~~math
 I\ll D+N\frac{\log(2N)}{\log p}\qquad(t=\pm uv).                     \tag{4}
~~~

When the allowed $L$ is less than two the trivial bound $I\le N$ suffices, on enlarging the absolute constant. [Free group and fixed-point resultant](a-second-cycle-in-the-projective-graph-of-ordinary-subset-sums.md#why-two-cycles-cannot-survive-the-lift)

## Ordinary binary endpoints and their probability laws

For the uniform set $S$ one has $\sum_{i<n}\partial_{x^i}S\le Y\log Y$. Indeed, let $Y_i$ count the sums after deleting site $i$. The projections of the lexicographically first word for each distinct endpoint contain at most $Y_i$ distinct words after this deletion. Otherwise one of the projected words could be replaced by a lexicographically smaller representative with the same partial endpoint. Loomis–Whitney gives $Y^{n-1}\le\prod_iY_i$. The translate by $x^i$ of the deleted support lies in $S\cap(S+x^i)$, so summing $1-Y_i/Y\le\log(Y/Y_i)$ proves the claim. [Deletion argument and spectral bound](overlap-of-ordinary-subset-sums-in-every-non-affine-projective-coordinate.md)

Take $A=B=S$. For (3) choose both movements at a site of normalized boundary at most $g$. For sufficiently small $g$ take $L$ a sufficiently small absolute multiple of $\log(1/g)$, rounded down. Then $K g\ll1/L$, while $L\log(4Y)/\log p\ll g\log(1/g)$ tends to zero, so this choice is eligible for every fixed $\epsilon$. For larger $g$ the trivial bound gives (1) by increasing the constant. For (4) take $u=x^i,v=x^j$ with $i+j=k$. There are $r_k$ choices and the sum of both normalized deficits over these choices is at most $2ng$. One pair suffices. Since $\log(4Y)/\log p\ll g$, (2) follows. The full-field case already has $g$ bounded below.

Finally let $\mu$ be the fair endpoint law. Each individual bit translation satisfies $\operatorname{TV}(\mu,\tau_{x^i}\mu)\le2\sqrt g$. In fact, at that site choose the longer of the two contiguous intervals having it as an end, of length $j\ge n/2$. The endpoint entropy increments of a fair word are nonincreasing by data processing (one more independent bit is added to the noise), and the boundary bit information is the $j$th increment. Reversing the list changes the coefficient ratio to $x^{-1}$, whose length-$j$ entropy equals that for $x$ by scaling and reordering. The increment is at most $H(\mu)/j\le2g$. Restoring the remaining independent bits only reduces information. If $\nu$ is the deleted-bit law and $\mu=(\nu+\tau_{x^i}\nu)/2$, Pinsker gives $\operatorname{TV}(\nu,\tau_{x^i}\nu)\le\sqrt{2I_i}$ from the bit information $I_i$, and convolution gives the same upper bound for the movement of $\mu$.

Apply (3) or (4) to every positive superlevel set of $\mu$ and integrate in its level. The integral of a directional deficit is precisely the total variation movement in that direction. The integral of the intersection is $\sum_z\min(\mu(z),(T_*\mu)(z))$. This bounds the probability of equality for any coupling with those marginals. In (3) use $L$ a sufficiently small constant times $\log(1/g)$ so that $K\sqrt g\ll1/L$. In (4) the individual bit bound works for every pair, right up to both ends of the $k$ interval. These are the asserted probability estimates.

The test for exponential growth requires some hyperbola to capture a positive fraction of a slow candidate's endpoints. Proving growth for the remaining sets, whose intersections are small for every choice of centers and scale, is open.
