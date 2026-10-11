#include <bits/stdc++.h>
using namespace std;

//#pragma GCC optimize("Ofast,no-stack-protector,unroll-loops,fast-math")
//#pragma GCC target("sse,sse2,sse3,ssse3,sse4.1,sse4.2,avx,avx2,popcnt,tune=native")
/*
compile flag:
g++ -std=c++14 -O2 -Wall -Wextra -pedantic -Wfloat-equal -Wshadow  -Wcast-align
-Wformat=2 -Wconversion -Wlogical-op -Wshift-overflow=2 -Wduplicated-cond -Wcast-qual
-D_GLIBCXX_DEBUG -D_GLIBCXX_DEBUG_PEDANTIC -ggdb3 test.cpp -o test
Open stack: Linker settings > other linker option: -Wl,--stack=67108864
*/

#define rep(i, a, b) for(int i = a; i < (b); ++i)
#define all(x) begin(x), end(x)
#define sz(x) (int)(x).size()
typedef long long ll;
typedef pair<int, int> pii;
typedef vector<int> vi;

int main() {
	cin.tie(0)->sync_with_stdio(0);
	cin.exceptions(cin.failbit);
}
