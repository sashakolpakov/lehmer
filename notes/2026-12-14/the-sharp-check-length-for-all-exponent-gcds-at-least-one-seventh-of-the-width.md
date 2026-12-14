# The sharp check length for all exponent gcds at least one seventh of the width

A binary message of length $m$ represents $U(T)=\sum_{i<m}u_iT^i$. Assign it a second binary polynomial $C_u$ of length $n$. Both ordinary sums are read at the same number. Require all $2^m$ pairs of readings to be different at each nontorsion algebraic unit whose minimal polynomial has exponent gcd at least $m/7$. The encoder knows $m$ and must use the same assignment for all those units. Exponent gcd means the gcd of the positive exponents with nonzero coefficient. Write $r_7(m)$ for the minimum such $n$. Then
```math
             3m/7-O(1)\ \le\ r_7(m)\ \le\ 3m/7+O(\log m).
```
Thus the sharp leading fraction for this interval of gcds is $3/7$. The lower bound already holds on irreducible substitutions of one cubic. A finite criterion below also applies to any fixed denominator in place of seven. Its constants can depend on that denominator. [The unrestricted two-reading problem](how-long-a-second-binary-reading-must-be-to-distinguish-every-message.md)

## The sharp bound for the ordinary first reading

Let $Y_m(x)$ denote the number of distinct ordinary subset sums. On the same entire interval of exponent gcds,
```math
      \frac{m}{7}\log_2 54
      \ \le\ \min_x \log_2 Y_m(x)
      \ \le\ \frac{m}{7}\log_2 54+O(1).
```
Thus the sharp exponent for the ordinary sums is $0.8221\ldots$ bits per site. Its extremal quadratic differs from the cubic governing the largest fiber and the check length.

Indeed the exact minima of the ordinary row support sizes at lengths zero through seven are $1,2,4,7,12,20,33,54$. The code below checks all eight entries. Each entry at $j$ is at least $54^{j/7}$, as one can check by seventh powers. The residue-class independence proved below multiplies these estimates over all rows. For the matching upper bound take $h=\lceil m/7\rceil$ and $x=\phi^{1/h}$ with $\phi=(1+\sqrt5)/2$. The polynomial $T^{2h}-T^h-1$ is irreducible for every $h$. Indeed a positive unit strictly between $1$ and $\phi$ in $\mathbb Q(\sqrt5)$ would have integral trace strictly between zero and one when its norm is negative, or strictly between two and $\sqrt5$ when positive. Taking the absolute constant coefficient of any proper monic factor of $T^h-\phi$ over that real field would give just such a unit. At $\phi$ the seven-site support has exactly 54 values. Padding the at most six short rows with zero gives at most $54^h$ first readings at $x$. When seven divides $m$, both bounds agree exactly.

## Bounding all gcds in an interval with one assignment

Write the native minimal polynomial as $Q(T^h)$ where $h$ is its exponent gcd. For $x$ a root, $1,x,\ldots,x^{h-1}$ are independent over $\mathbb Q(x^h)$ by the degrees of the two minimal polynomials. Thus a reading at $x$ determines the separate readings at $x^h$ on the residue classes modulo $h$. Whenever distinct first messages collide, a nonzero signed row is divisible by $Q$, so $Q$ belongs to the finite list $\mathcal Q_K$ of all noncyclotomic unit factors of signed words of length at most $K$ if $h\ge m/K$. Only $h<m$ need be considered. All logarithms below are in base two.

For an ordinary row of $j$ bits, let $b_Q(j)$ be the maximum number giving the same remainder modulo $Q$, and $e_Q(j)$ the Shannon entropy of the remainder for a uniform row. Write $B_Q(t)$ for the piecewise linear interpolation of $\log b_Q(j)$ and $E_Q(t)$ for that of $e_Q(j)$ on $t\ge0$. There is a sufficient test on finitely many piecewise linear functions. Given $K\ge2$ and $c>0$, assume
```math
                    E_Q(ct)\ \ge\ B_Q(t)
                   \qquad (2\le t\le K,\quad Q\in\mathcal Q_K).
```
Then one encoder with $cm+O_{c,K}(\sqrt{m\log m})$ check bits suffices for all exponent gcds $h\ge m/K$ simultaneously.

Indeed $h\ge m/2$ already gives discrete first readings since $\deg Q\ge2$. At each remaining $(h,Q)$ the number of first words sharing any given first reading is at most $2^{h B_Q(m/h)}$ by independence of rows. For a uniform length-$`n`$ check word $V$, let $L_{h,Q}(V)$ be minus the log probability of its own check reading. This is a sum of independent row contributions of mean $hE_Q(n/h)$ in total. For $n=cm+o(m)$ each contribution is bounded by a constant depending on $c,K$. Every successive increment of $e_Q(j)$ is positive. The next bit adds a fair nonzero translate of the old finite law on the additive group of $\mathbb Q[T]/Q$, and strict concavity increases entropy since a finite support cannot be invariant under that translation. Taking the minimum on the finitely many relevant $Q,j$ gives a positive lower bound for the slopes of $E_Q$. Increase $cm$ by $A\sqrt{m\log m}$ and round up. For sufficiently large $A$, Hoeffding's inequality and a union bound over at most $m|\mathcal Q_K|$ candidates imply that a set $G$ of more than half the check words satisfies
```math
                   L_{h,Q}(V) > hB_Q(m/h)+\log(2m|\mathcal Q_K|)+1
```
at every candidate. For a uniform word conditioned to lie in $G$, every specified check value at $(h,Q)$ has probability at most twice the resulting upper bound for its unconditioned mass: if its fiber meets $G$, read $L_{h,Q}$ at any member, and otherwise its conditional probability is zero. Assign the words $C_u$ successively. Each candidate rules out the check readings of at most $2^{hB_Q(m/h)}$ earlier messages sharing the current first reading. The total forbidden probability is less than one, proving the assertion. Any successful assignment can be found by exhaustive finite search using rational gcds.

## The upper bound at seven with logarithmic overhead

For $j=0,\ldots,7$ the maxima of $b_Q(j)$ over all candidates in $\mathcal Q_7$, and over just its degree-two members, are respectively
```math
        (1,1,1,2,2,3,4,8),\qquad (1,1,1,2,2,3,4,5).
```
There are 502 distinct candidates and the quadratic ones are $T^2\pm T-1$. The finite check at the end verifies the table. Consequently every first fiber has size at most $2^{3m/7}$, improved to $2^{m/3}$ for the quadratics. This follows row by row since the first table is bounded by $2^{3j/7}$ and the second by $2^{j/3}$ at all eight indices.

Take $D=\lceil A\log(m+2)\rceil$ and $n=\lceil3m/7\rceil+D$. For large $m$ every check row has at most four bits. For each candidate let $V_{h,Q}$ be the base-two log of the size of a uniform check word's own fiber. When $\deg Q\ge3$ the first three sites in each row are independent. At most $D$ rows have a fourth site. On four sites a nonzero signed multiple of $Q$ can only be $\pm Q$, with $Q$ cubic and signed. Its number of nonzero coefficients is at least three, since a signed binomial has only zero or torsion roots. Precisely the two required bit patterns on that support can give a duplicate. The log fiber size on each such row is thus zero or one, with probability of one at most $1/4$. Independent rows and the Chernoff bound give
```math
             \Pr(V_{h,Q}>D/2)\le e^{-c_0D}
```
for an absolute $c_0>0$.

For the quadratic candidates the contributions again lie in $[0,1]$ by the four-site table. Rows with at most two sites contribute zero, and a three-site row contributes one with probability $1/4$ by its full three-term relation. There are at most $D$ four-site rows. In particular
```math
   \mathbb E V_{h,Q}\le (n-2h)_+/4+D\le m/28+O(D).
```
Hoeffding's inequality gives $\Pr(n-V_{h,Q}<m/3+D)\le e^{-c_1m}$ for all sufficiently large $m$, since $3/7-1/28=11/28>1/3$. With $A$ sufficiently large both bounds hold simultaneously outside a union of measure less than $1/2$ over the at most $502m$ candidates. On the remaining check words the reading has mass at most $2^{-3m/7-D/2}$ at every candidate of degree at least three and at most $2^{-m/3-D}$ at either quadratic for each $h$. Conditioning there and using the previous greedy assignment with the two first-fiber estimates proves $r_7(m)\le n$.

## Why the cubic forces the full leading term

Let $\theta>1$ satisfy $\theta^3=\theta+1$. In its real cubic field $K=\mathbb Q(\theta)$ there is no positive algebraic unit $u$ strictly between $1$ and $\theta$. Such a unit would generate $K$, which has two nonreal embeddings, and their values at $u$ would be conjugate of modulus $u^{-1/2}$ by the norm. Write the minimal polynomial as $T^3-aT^2+bT-1$. The trace bound gives $-1<a<4$ since $1<u<\theta<4/3$. Moreover $b=au-u^2+u^{-1}$ decreases strictly for $1<u\le\theta$ because $2u+u^{-2}>3\ge a$. The endpoint values are $a$ and $a\theta-1\ge a-1$. There is no possible integer $b$.

It follows that $T^h-\theta$ is irreducible over $K$ for every $h\ge1$. A monic factor of degree $0<j<h$ would have a real constant term of absolute value $\theta^{j/h}$, since all roots have modulus $\theta^{1/h}$. That constant is an algebraic unit as a product of units. This contradicts the preceding interval bound. Hence $T^{3h}-T^h-1$ is irreducible over the rationals and has exponent gcd $h$.

In seven bits the messages numbered $31,46,51,56,71,76,81,96$ all have value $2\theta^2+3\theta+2$, taking the least significant bit first. Put $h=\lceil m/7\rceil$. At least $h-6$ residue classes have seven sites for all sufficiently large $m$. Choose any of the eight listed words independently in each such row and fix the others. At $\theta^{1/h}$ at least $8^{h-6}$ first messages have the same value, forcing at least $3h-18$ binary check sites. This proves the lower bound at every large width.

## Exact finite calculation

The PARI/GP code enumerates all signed words of length seven, then computes each fiber by sorting the vectors of ordinary binary remainders. Padding with zeros includes every shorter signed relation.
```gp
word(i,k)=sum(j=0,k-1,bittest(i,j)*x^j);
fib(P,W)=my(d=poldegree(P),L=vecsort(apply(w->vector(d,i,polcoef(lift(Mod(w,P)),i-1)),W)),t=1,b=1);for(i=2,#L,if(L[i]==L[i-1],t++,t=1);b=max(t,b));b;
candidates(k)=my(S=List());for(u=0,3^k-1,my(F=sum(j=0,k-1,((u\3^j)%3-1)*x^j));if(poldegree(F)<2,next);my(A=factor(F)[,1]);for(i=1,#A,if(A[i]!=x&&!poliscyclo(A[i]),listput(S,A[i]))));Set(Vec(S));
V=candidates(7);V2=select(p->poldegree(p)==2,V);
if(#V!=502||V2!=Set([x^2-x-1,x^2+x-1]),error("factor list"));
tab(A)=vector(8,i,my(k=i-1,W=vector(2^k,j,word(j-1,k)));vecmax(apply(p->fib(p,W),A)));
if(tab(V)!=[1,1,1,2,2,3,4,8]||tab(V2)!=[1,1,1,2,2,3,4,5],error("fiber table"));
ways(P,W)=#Set(apply(w->lift(Mod(w,P)),W));
supp=vector(8,i,my(k=i-1,W=vector(2^k,j,word(j-1,k)));vecmin(apply(p->ways(p,W),V)));
if(supp!=[1,2,4,7,12,20,33,54]||!vecmin(vector(8,i,supp[i]^7>=54^(i-1))),error("support table"));
if(ways(x^2-x-1,vector(128,j,word(j-1,7)))!=54,error("quadratic support"));
P=x^3-x-1;W=[31,46,51,56,71,76,81,96];
if(!vecmin(apply(i->lift(Mod(word(i,7),P))==2*x^2+3*x+2,W)),error("cubic fiber"));
```
