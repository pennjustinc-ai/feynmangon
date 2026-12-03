#include <stdint.h>
#include <stddef.h>
void execute(uint8_t *s, const uint32_t *g, const uint32_t *map, size_t n, uint8_t active, int back) {
  for(size_t j=0;j<n;j++) {
    size_t k=3*(back ? n-1-j:j);
    if(s[map[g[k]]]==active) {uint32_t a=map[g[k+1]],b=map[g[k+2]];uint8_t t=s[a];s[a]=s[b];s[b]=t;}
  }
}
