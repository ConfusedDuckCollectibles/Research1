#pragma once
#include "data.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using U=uint64_t;
template<int N> struct Mask{
    static constexpr int K=N/64;
    array<U,K>x{};
    bool any()const{for(U a:x)if(a)return true;return false;}
    int take()const{for(int i=0;i<K;i++)if(x[i])return i*64+__builtin_ctzll(x[i]);return -1;}
    int n()const{int k=0;for(U a:x)k+=__builtin_popcountll(a);return k;}
    Mask operator&(const Mask& b) const {Mask a;for(int i=0;i<K;i++)a.x[i]=x[i]&b.x[i];return a;}
    void subtract(const Mask& b){for(int i=0;i<K;i++)x[i]&=~b.x[i];}
    void del(int a){x[a/64]&=~(U(1)<<(a%64));}
    void add(int a){x[a/64]|=U(1)<<(a%64);}
    bool has(int a)const{return x[a/64]>>(a%64)&1;}
};
