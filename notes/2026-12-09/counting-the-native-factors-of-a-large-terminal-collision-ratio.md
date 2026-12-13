# Counting the native factors of a large terminal collision ratio

Put \(X=2^{n-1}\), take primes \(X<p<2X\), and consider \(y\) of multiplicative order greater than \(\sqrt p\). Write \(c_j(y)\) for the fair collision probability on the first \(j\) power sites and \(r_n(y)=c_{n+1}(y)/c_n(y)\). Use the same notation at a root of a monic irreducible unit polynomial \(P\) over \(\mathbb Q\). Write \(H(P)=\ln M(P)\). Fix \(0<\delta<1/2\), take \(0<\eta=\eta_n\le1/20\), and put \(h=\eta+1/n\). Count the field multipliers with
\[
                c_n(y)\ge p^{-\delta},\qquad r_n(y)>1-\eta.
\]

Consider the finite list \(\mathcal L\) of all nontorsion irreducible monic unit polynomials satisfying
\[
              \deg P\le 8nh,\qquad H(P)\le4h.
\]
Its entire degree \(S=\sum_{P\in\mathcal L}\deg P\) is at most \(\exp[O(1+nh^2)]\), with an absolute constant. Outside \(O(X^{2\delta} n\ln(2n))\) primes, every counted multiplier is a root of a list member. In particular the count itself is at most \(\exp[O(1+nh^2)]\), allowing every counted multiplier to have a different factor.

For the list bound use the Dubickas–Konyagin estimate \(\exp[O(dh+\sqrt d)]\) at degree \(d\). At every occupied degree, Dobrowolski's bound gives \(\sqrt d+\ln(2d)\ll dh\), uniformly including bounded degrees. Sum the estimate through the largest occupied degree and count its possible prime-field roots. [Degree-wise count and absorption of the square-root term](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad)

For the detection step, use two independent fair binary difference words of width \(n+1\). The first hits the mark with opposite terminal bits with probability \(q_y=(r_n(y)-1/2)c_n(y)\). Any marked irreducible factor of this word after trimming is a nontorsion unit of degree at most \(n\). For such a factor put \(E_j(y,P)=c_j(y)-c_j(P)\ge0\). The sum over all dyadic marks of the expected value, on the first hit, of the maximum \(E_{n+1}(y,P)\) over its marked factors is \(O(\ln(2n))\). Indeed, for the second word each extra modular hit contributes \(\ln p\) to the log norm at the first factor. Distinct evaluation ideals charge distinct prime-field roots, and the first word has total factor degree at most \(n\) and total log measure at most \(\tfrac12\ln(n+1)\). If every possible factor costs more than \(c_n(y)/n\), the mark contributes at least \(q_y c_n(y)/n\gg X^{-2\delta}/n\). Removing the indicated primes supplies a factor with \(c_{n+1}(P)\ge (1-h)c_n(y)\), hence \(r_n(P)\ge1-h\). The native bounds \(2r_n(P)-1\le e^{-H(P)}\) and \(\deg P\le8n r_n(P)(1-r_n(P))\) put it in the list. [Two-word charge and native degree bound (5)](a-single-terminal-collision-ratio-at-each-prime.md)

## A comparison for the whole list at the same prime

Fix \(b>0\). In addition to the preceding exceptional primes, remove at most
\[
             O\!\left(n S^2+S n\,X^{\delta+b}\ln(2n)\right)             \tag{1}
\]
primes. On every remaining prime the lists of roots of distinct \(P\in\mathcal L\) are disjoint. At every root of every member, simultaneously for \(1\le j\le n+1\),
\[
                       0\le E_j(y,P)\le p^{-\delta-b}.                  \tag{2}
\]
This includes roots that were never screened by their measured ratio or order.

For distinct list members the resultant is a nonzero integer of logarithm \(O(n^2)\) in absolute value, meaning \(\ln|\operatorname{Res}(P,Q)|=O(n^2)\). For example bound every elementary symmetric coefficient of the second polynomial by its Mahler measure times the corresponding binomial coefficient, then multiply its evaluations over the roots of the first. Thus pairwise overlap costs \(O(n)\) dyadic primes for each pair. For a fixed \(P,j\), a single unrestricted fair difference word that is nonzero at \(P\) has log norm at most \((\deg P)\ln(n+1)+nH(P)\). Its prime-root pairs cost at most this quantity divided by \(\ln X\), using comaximal evaluation ideals as above. Averaging over this word gives \(\sum_{p,y:P(y)=0} E_j(y,P)\ll\ln(2n)\). Summation over the list and widths, then Markov's inequality, proves (1)–(2). The same calculation applies per member of any prescribed collection of site masks, with one factor equal to the size of the collection in place of \(n+1\).

Let \(k_p(P)\) count the distinct roots of \(P\bmod p\) of order greater than \(\sqrt p\). The following two lists bound the original count by summing \(k_p(P)\) over each of them. For a lower bound retain the members satisfying
\[
      c_n(P)\ge p^{-\delta},\qquad r_n(P)>1-\eta+2p^{-b}.
\]
For an upper bound retain those satisfying
\[
      c_n(P)\ge(1-p^{-b})p^{-\delta},\qquad r_n(P)>1-\eta-3p^{-b}.
\]
In the lower bound (2) makes the measured denominator at most \((1+p^{-b})c_n(P)\), and the numerator can only increase on reduction. For the upper bound the initial detection finds a member, its root list is disjoint from all others, and (2) changes the numerator and denominator by at most \(p^{-b}c_n(y)\). Thus prime root multiplicities are retained exactly, with uncertainty only in the two threshold margins. At a counted mark, (2) also bounds the total variation between the native and measured ordered pairs conditional on a collision by \(2p^{-b}\) at every one of the indicated widths. Indeed the former event is contained in the latter and \(c_j(y)\ge c_{n+1}(y)\ge c_n(y)/2\).

For example if \(\eta_n\to0\) and \(\delta=b=1/3\), the cost including detection is \(X^{2/3+o(1)}\) primes and the relative error at every counted mark is \(O(p^{-1/3})\). A comparison without any exceptional prime for a known list member is available when \(8nh\ln(n+1)+4nh<\ln X\). Then every nonzero signed difference through width \(n+1\) has norm less than \(p\) and the entire binary partition transfers at every root. The initial detection of a list member still has the exceptional set stated above.

## When different multipliers have different factors

Each member has a unique expression \(P_0(T^g)\) with the gcd of the positive exponents of \(P_0\) equal to one. The core \(P_0\) is irreducible. Over the field generated by a root of \(P_0\), its \(g\)-th root has full relative degree \(g\), since the composed polynomial is irreducible. The residue classes of the exponents modulo \(g\) are independent. Therefore the native ratio at width \(n\) of this member is exactly \(r_{\lfloor n/g\rfloor}(P_0)\).

For \(0<t<1/2\) let \(U_t(P_0)\) be the least integer \(u\) with \(r_u(P_0)>1-t\), or infinity if there is none. At a prime satisfying (1)–(2), choose \(t=\eta+4p^{-b}<1/2\). For any collection of possible cores, the number of **distinct labels** among the counted marks with those cores is at most
\[
     \sum_{P_0}\left\lfloor\frac{n}{U_t(P_0)}\right\rfloor
               \le n\sum_{P_0:U_t(P_0)<\infty}\frac{8t}{\deg P_0}.     \tag{3}
\]
A finite \(U_t\) is at least \(\deg P_0\), by overlap at the last bit, and (5) of the terminal-ratio paper gives the last inequality. Also \(H(P_0)<-\ln(1-2t)\) for every such core. In particular any fixed finite set of cores gives \(O(n)\) distinct labels uniformly over all eligible roots. The same conclusion holds for the division hull of any fixed finitely generated group of units, or of the units of a fixed field with the Bogomolov property, by the finite-core theorem at bounded measure. The bound also holds for an infinite collection if its small-measure cores have summable reciprocal degrees. This controls the all-different case under a weaker hypothesis than finiteness. A general \(O(n)\) estimate would require further arithmetic information about the collected factors or their reductions. [Finite cores in division hulls](counting-slow-multipliers-after-removing-their-rotational-multiplicity.md#finitely-many-polynomials-in-a-fixed-division-hull)

## A joint collision charges the sum of the distinct native degrees and measures

For a nonempty set \(Y\) of high-order marks let \(c_j(Y)\) be the probability that the same two fair words agree at every member, and write \(r_n(Y)=c_{n+1}(Y)/c_n(Y)\). Adopt the same \(h,\delta,\eta,\mathcal L,S\) and the same exceptional-prime budget as above, up to absolute constants. Simultaneously for **every** \(Y\) with
\[
                       c_n(Y)\ge p^{-\delta},\qquad r_n(Y)>1-\eta ,
\]
each member belongs to the prime root set of a unique catalogue label. The squarefree product \(F_Y\) of the different labels encountered obeys
\[
             \deg F_Y\le D_0:=8nh,\qquad \ln M(F_Y)\le H_0:=4h.          \tag{4}
\]
Both quantities in (4) add over different factors. Individual terminal ratios at the coordinates of \(Y\) need no preliminary screening.

To see the simultaneous detection, sample independent fair difference words \(W,V\) of width \(n+1\). For each prime flag the event that \(W\) has opposite terminal bits, and a common field root \(z\) of the two words has a trimmed marked factor of \(W\) that does not divide \(V\). The sum over dyadic primes of the probability of this event is \(O(\ln(2n))\). This follows by charging all offending prime-root pairs to the nonzero resultants, as in the first section. Hence outside \(O(X^{2\delta}n\ln(2n))\) primes that single event has probability at most \((2X)^{-2\delta}/(8n)\).

At a fixed remaining prime let \(W\) hit every member of \(Y\) with opposite terminal bits. This has probability \(q_Y=(r_n(Y)-1/2)c_n(Y)\). Form the product \(F(W,Y)\) of all distinct trimmed factors of \(W\) marked at any member of \(Y\). Every \(V\) divisible by this product hits all of \(Y\). If \(V\) hits all of \(Y\) without that divisibility, the flagged event occurs. Consequently some hitting \(W\) has
\(c_{n+1}(Y)-c_{n+1}(F(W,Y))\le (2X)^{-2\delta}/(8n q_Y)\le c_n(Y)/n\).
Here a native collision means divisibility by the whole product. Also \(c_n(F(W,Y))\le c_n(Y)\), so the native ratio is at least \(1-h\). Every factor is nontorsion by the order screen.

The native one-step estimates apply to this squarefree product. Evaluate its root simultaneously at all the conjugates in the direct product of the number fields. The columns of consecutive powers through its degree form an invertible Vandermonde matrix on the distinct roots. On the realified expanding coordinates multiplication has absolute determinant \(M(F(W,Y))\), so the expanding Gram argument bounds \(2r_n(F(W,Y))-1\) by \(M(F(W,Y))^{-1}\). The two-ended leverage estimate on all the coordinates gives \(\deg F(W,Y)\le8n r_n(F(W,Y))(1-r_n(F(W,Y)))\); the product divides the terminal word so its degree is at most \(n\) as required there. These imply (4), placing every factor in \(\mathcal L\). The pairwise resultant exclusions in (1) then identify \(F(W,Y)=F_Y\).

There is a stronger common comparison at that same budget. In the one-word proof of (2), apply Markov to the **sum** of the excesses over all roots of all catalogue labels, at each width. On a remaining prime this sum is at most \(p^{-\delta-b}\). Except with this probability, a fresh sampled word's zero pattern on every catalogue root is exactly the pattern given by integral divisibility by the corresponding labels. Thus the probability of any predicate of these zeros differs by at most \(p^{-\delta-b}\) between the two readings. In particular, at every heavy joint test above all the earlier joint collisions, including their conditional tape laws, have the same \(O(p^{-b})\) accuracy as in (2).

## Sampling tuples from a set of candidate multipliers

Let \(A\) be any set of \(N>0\) high-order multipliers at a remaining prime. By Dobrowolski there is an absolute constant \(c>0\) such that every catalogue member has log measure at least \(g_n=c(\ln\ln(5n)/\ln(2n))^3\). Put \(R=\lfloor H_0/g_n\rfloor\). Draw \(k\ge1\) marks uniformly from \(A\), independently or without replacement when \(k\le N\), and let \(Y\) be their set. For \(N>D_0\),
\[
 \Pr\{c_n(Y)\ge p^{-\delta},\ r_n(Y)>1-\eta\}
       \ \le\ \Pr\{\operatorname{Bin}(k,1-D_0/N)\le R\}.                \tag{5}
\]

Call a prefix admissible if all its marks have labels, their total distinct degree is at most \(D_0\), and at most \(R\) distinct labels have occurred. Every prefix of a successful tuple is admissible by (4). Given an admissible prefix, the probability that the next mark belongs to a label already seen is at most \(D_0/N\), since the total number of its distinct prime-field roots is at most its degree. Without replacement, after \(i\) draws that probability is at most \((D_0-i)/(N-i)\le D_0/N\). Count a draw exposing an unlabelled mark as new and stop keeping the actual record at the first inadmissible prefix. After that prefix record a new draw at every remaining step. The conditional probability of recording a new draw is everywhere at least \(1-D_0/N\). Coupling the indicators with independent uniform random numbers gives the binomial domination in (5), because success requires at most \(R\) new draws.

For example, if \(N\ge16D_0\) and \(k\ge\max(1,2R)\), even the elementary bound \(2^k(D_0/N)^{k-R}\) is at most \(2^{-k}\). Thus a positive fraction of successful tests of this arity forces \(N=O(nh)\) when the arity diverges. For fixed \(0<\eta\le1/20\) the required arity is \(O(1+\eta(\ln n/\ln\ln n)^3)\). If every tuple of size at most \(R+1\) succeeds, then \(N\le D_0\): there cannot be \(R+1\) different labels, and taking one representative per label bounds their combined degree by (4). These are conditions on the joint observations.

## Many large marginal ratios with no common nontrivial return

Fix a nontorsion unit \(\beta\) of degree \(d\) and log measure \(H<\delta\ln2\), and a number \(1/2<R_0<e^{-H}\). There are constants \(c_\beta'>0\) and an integer \(s\), depending also on the two cutoffs, with the following property. On a positive proportion of primes in every sufficiently large dyadic shell there are at least \(c_\beta'n\) different marks of a common order greater than \(\sqrt p\), all with different irreducible labels. Each has \(c_n\ge p^{-\delta}\) and the same \(r_n>R_0\). Yet **every** \(s\) of them have completely injective joint binary sums through width \(n+1\), so their joint ratio is \(1/2\).

Choose \(\epsilon>0\) with \(H+\epsilon<\delta\ln2\). At the fixed seed, the set of signed sums with ternary digits at width \(v\) has at most \(\exp[(H+\epsilon)v]\) elements at every sufficiently large \(v\). This follows from the usual fixed-lattice conjugate box bound \(O_\beta((1+v)^d e^{vH})\), since the bounded digit alphabet changes only its constant. The binary support bound gives \(c_v(\beta)\ge\exp[-(H+\epsilon)v]\) there. By telescoping and the same support bound at arbitrarily small positive height slack, choose a fixed \(u\) in this range with \(r_u(\beta)>R_0\).

For each \(k\in(n/(u+1),n/u]\) avoiding the fixed finite set of prime divisors in the binomial irreducibility criterion, \(P_\beta(T^k)\) is irreducible of degree \(kd\). On a fixed positive proportion of primes there is a reduction \(z\) of \(\beta\) of order greater than \(\sqrt p\) and \(\gg_{\beta,u} n\) such \(k\) coprime to \(p-1\). This is the fixed-seed splitting and short-interval sieve with its auxiliary divisor set to one. The unique \(k\)-th root \(y_k\) has the same order as \(z\); different \(k\)'s give different roots since this order exceeds \(n\). [Splitting, order and coprime strides](a-single-terminal-collision-ratio-at-each-prime.md#one-native-ratio-appears-at-more-than-any-fixed-multiple-of-the-width)

At each radical the lengths of the \(k\) independent lanes at width \(n+1\) lie in \(\{u,u+1\}\). There are at most \(\exp[(H+\epsilon)(n+1)]\) distinct native signed endpoints. For each nonzero endpoint choose one signed representative. Its absolute norm has logarithm at most \(kd\ln(n+1)+nH=O_{\beta,u}(n\ln n)\), so it excludes \(O_{\beta,u}(\ln n)\) dyadic primes, simultaneously at every reduction. Over the \(O(n)\) strides the total discarded is \(X^{(H+\epsilon)/\ln2+o(1)}=o(X/\ln X)\). At each remaining \(y_k\) the complete signed return test through site \(n\) is consequently divisibility by \(P_\beta(T^k)\). The lane formula gives \(r_n(y_k)=r_u(\beta)\) and \(c_n(y_k)\ge\exp[-(H+\epsilon)n]\ge p^{-\delta}\) eventually.

Take \(s=\lceil(u+1)/d\rceil\). A nonzero signed polynomial through site \(n\) returning at \(s\) of the selected marks would be divisible by \(s\) distinct irreducible polynomials, each of degree \(kd>nd/(u+1)\). Their degree sum exceeds \(n\). This proves the joint injectivity. For Lehmer's degree-ten unit and \(\delta=1/3\) one can take \(R_0=0.85\). Under failure of Lehmer every fixed \(R_0<1\) above \(1/2\) occurs in this way after choosing a sufficiently small unit. The marginal tests alone therefore do not supply the sampled joint hypothesis of (5).
