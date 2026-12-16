// Cellface: human fibroblasts in flat brightfield crawl into the time.
// Each minute cells migrate to their new digit segments; at each hour a
// rounded cell in the colon divides; every cell divides about once a day, so
// the culture doubles daily until it is confluent; a wrist tap passages the
// culture back to 34 cells (a single tap just shuffles them).
#include <pebble.h>

#define MAX_CELLS 80
#define N_CELLS 34
#define MAX_PROCS 4
#define MAX_TARGETS 28
#define N_DEBRIS 46
#define FRAME_MS 40
#define PI_F 3.14159265f
#define TWO_PI_F 6.2831853f
#define HALF_PI_F 1.5707963f
#define BASE_L 48.0f
#define BASE_W 11.0f
#define DIV_MS 3400
// per-minute chance per cell of dividing, in parts per million:
// doubling once a day = ln(2) / 1440 = 481 ppm
#ifdef FAST_GROWTH
#define DIV_PPM 20000
#else
#define DIV_PPM 481
#endif

enum { ROLE_FRONT, ROLE_REAR, ROLE_SIDE };

// ---------------------------------------------------------------- math
static uint32_t s_rng = 0x9E3779B9u;
static uint32_t rng_next(void) {
  s_rng ^= s_rng << 13;
  s_rng ^= s_rng >> 17;
  s_rng ^= s_rng << 5;
  return s_rng;
}
static float rnd(float a, float b) { return a + (b - a) * ((rng_next() & 0xFFFF) / 65535.0f); }
static bool chance(float p) { return rnd(0, 1) < p; }
static float fab(float x) { return x < 0 ? -x : x; }
static float clampf(float x, float a, float b) { return x < a ? a : (x > b ? b : x); }
static float lerpf(float a, float b, float t) { return a + (b - a) * t; }
static float smooth(float e0, float e1, float x) {
  x = clampf((x - e0) / (e1 - e0), 0, 1);
  return x * x * (3 - 2 * x);
}
static float fsqrt(float x) {
  if (x <= 0) return 0;
  union { float f; uint32_t i; } u = { x };
  u.i = 0x1fbd1df5 + (u.i >> 1);
  float y = u.f;
  y = 0.5f * (y + x / y);
  y = 0.5f * (y + x / y);
  return 0.5f * (y + x / y);
}
static int32_t to_ang(float r) {
  int32_t a = (int32_t)(r * (TRIG_MAX_ANGLE / TWO_PI_F)) % TRIG_MAX_ANGLE;
  return a < 0 ? a + TRIG_MAX_ANGLE : a;
}
static float fsin(float r) { return sin_lookup(to_ang(r)) / (float)TRIG_MAX_RATIO; }
static float fcos(float r) { return cos_lookup(to_ang(r)) / (float)TRIG_MAX_RATIO; }
static float fatan2(float y, float x) {
  float m = fab(x) > fab(y) ? fab(x) : fab(y);
  if (m < 1e-4f) return 0;
  float k = 16000.0f / m;
  float r = atan2_lookup((int16_t)(y * k), (int16_t)(x * k)) * (TWO_PI_F / TRIG_MAX_ANGLE);
  return r > PI_F ? r - TWO_PI_F : r;
}
static float wrapa(float d) {
  while (d > PI_F) d -= TWO_PI_F;
  while (d < -PI_F) d += TWO_PI_F;
  return d;
}
static float alerp(float a, float b, float t) { return a + wrapa(b - a) * t; }
static float flip_near(float a, float ref) { return fab(wrapa(a - ref)) > HALF_PI_F ? a + PI_F : a; }

static uint32_t now_ms(void) {
  time_t s;
  uint16_t ms;
  time_ms(&s, &ms);
  return (uint32_t)s * 1000u + ms;
}

// taper profiles (1-t)^k for k = 1.5, 2, 2.5, 3; fan = (1-t)^0.5; sin(pi t)
static float s_taper[4][9], s_fan[9], s_sinpi[9], s_ecos[12], s_esin[12];
static void init_tables(void) {
  for (int i = 0; i <= 8; i++) {
    float x = 1.0f - i / 8.0f, sx = fsqrt(x);
    s_taper[0][i] = x * sx;
    s_taper[1][i] = x * x;
    s_taper[2][i] = x * x * sx;
    s_taper[3][i] = x * x * x;
    s_fan[i] = sx;
    s_sinpi[i] = fsin(PI_F * i / 8.0f);
  }
  for (int j = 0; j < 12; j++) {
    s_ecos[j] = fcos(j * TWO_PI_F / 12);
    s_esin[j] = fsin(j * TWO_PI_F / 12);
  }
}

// ---------------------------------------------------------------- model
typedef struct {
  uint8_t role, kidx, fray;
  float ang, lenK, hbK, bend, fil, filA, fs;
} Proc;

typedef struct {
  float x, y, a, L, W, m;
  float lk, wk, bodyK, nk, nar, noff;
  Proc procs[MAX_PROCS];
  uint8_t np, nn, ngr, nmt;
  int8_t gr[8][2];
  int8_t mt[16][3];
  bool free, dying, has_home, anim, dividing;
  uint32_t div_t0;
  float tx, ty, ta, tL, tW;  // where the cell is heading
  float hx, hy, ha, hL, hW;
  // animation
  float x0, y0, a0, L0, W0, x1, y1, a1, L1, W1, tr, wob, ms;
  // tidy: 0 = spare cell (fully spindly), 1 = digit cell (slimmer, shorter side extensions)
  float tidy, tidy0, tidy1;
  uint32_t t0, dur;
} Cell;

typedef struct { float x, y, a, L, W; } Target;

typedef struct {
  bool active, spawned;
  uint8_t k;
  uint32_t t0, dur;
} Mitosis;

typedef struct {
  bool nuc_on, body_on, mito_on;
  uint32_t nuc, body, mito;
} Settings;

typedef struct {
  GColor bg, body, line, nf, nl, dot, gr, chr, rnd, mito, deb;
  bool mito_on;
} Pal;

static Window *s_window;
static Layer *s_layer;
static AppTimer *s_timer;
static Cell s_cells[MAX_CELLS];
static int s_ncells;
static Mitosis s_mit;
static uint32_t s_reform_at;
static bool s_reform;
static char s_str[5] = "0000";
static uint8_t s_which;
static float S, CX, CY;
static GPoint s_debris[N_DEBRIS];
static uint8_t s_debris_sz[N_DEBRIS];
static Settings s_set = { false, false, false, 0x0055FF, 0x55FF55, 0xFF0000 };
static Pal P;

#define SETTINGS_KEY 1
#define POP_KEY 2

typedef struct { int32_t n; int32_t t; } Pop;
#define FX(v) (CX + ((v) - 130.0f) * S)
#define FY(v) (CY + ((v) - 130.0f) * S)

// ---------------------------------------------------------------- palette
static GColor dk(GColor c) {
  GColor o = c;
  o.r = c.r ? c.r - 1 : 0;
  o.g = c.g ? c.g - 1 : 0;
  o.b = c.b ? c.b - 1 : 0;
  return o;
}
static GColor lt(GColor c) {
  GColor o = c;
  o.r = c.r < 3 ? c.r + 1 : 3;
  o.g = c.g < 3 ? c.g + 1 : 3;
  o.b = c.b < 3 ? c.b + 1 : 3;
  return o;
}
static void build_palette(void) {
  P.bg = GColorLightGray;
  P.body = GColorWhite;
  P.line = GColorDarkGray;
  P.nf = GColorWhite;
  P.nl = GColorDarkGray;
  P.dot = GColorBlack;
  P.gr = GColorDarkGray;
  P.chr = GColorBlack;
  P.rnd = GColorWhite;
  P.deb = GColorDarkGray;
  if (s_set.body_on) {
    GColor b = GColorFromHEX(s_set.body);
    P.body = b; P.line = dk(b); P.nf = b; P.nl = dk(b);
    P.gr = dk(b); P.dot = dk(dk(b)); P.rnd = lt(b);
  }
  if (s_set.nuc_on) {
    GColor n = GColorFromHEX(s_set.nuc);
    P.nf = n; P.nl = dk(n); P.dot = dk(n); P.chr = n;
  }
  P.mito_on = s_set.mito_on;
  P.mito = GColorFromHEX(s_set.mito);
}

// ---------------------------------------------------------------- cells
static void make_proc(Proc *p, uint8_t role) {
  bool side = role == ROLE_SIDE;
  p->role = role;
  p->ang = side ? (chance(.5f) ? 1 : -1) * rnd(.7f, 2.4f) : (role == ROLE_REAR ? PI_F : 0) + rnd(-.12f, .12f);
  p->lenK = side ? rnd(.25f, .55f) : rnd(.88f, 1.1f);
  p->hbK = side ? rnd(.2f, .4f) : rnd(.65f, 1.0f);
  p->kidx = rng_next() % 4;
  p->bend = rnd(-1, 1);
  p->fil = chance(side ? .8f : .6f) ? rnd(4, side ? 14 : 10) : 0;
  p->filA = rnd(-.35f, .35f);
  p->fray = rng_next() % 4;
  p->fs = rnd(0, 6);
}

static void make_cell(Cell *c, float L, float W, float x, float y) {
  memset(c, 0, sizeof(*c));
  c->x = x; c->y = y; c->a = rnd(0, PI_F); c->L = L; c->W = W;
  make_proc(&c->procs[0], ROLE_FRONT);
  make_proc(&c->procs[1], ROLE_REAR);
  c->np = 2;
  if (chance(.55f)) make_proc(&c->procs[c->np++], ROLE_SIDE);
  if (chance(.22f)) make_proc(&c->procs[c->np++], ROLE_SIDE);
  c->lk = rnd(.88f, 1.12f); c->wk = rnd(.8f, 1.35f); c->bodyK = rnd(.85f, 1.25f);
  c->nk = rnd(.8f, 1.2f); c->nar = rnd(.5f, .75f); c->noff = rnd(-.15f, .1f);
  c->nn = 1 + rng_next() % 3;
  c->ngr = 3 + rng_next() % 5;
  for (int i = 0; i < c->ngr; i++) { c->gr[i][0] = (int8_t)rnd(-100, 100); c->gr[i][1] = (int8_t)rnd(-100, 100); }
  c->nmt = 9 + rng_next() % 8;
  for (int i = 0; i < c->nmt; i++) {
    float u = rnd(-1, 1);
    float uu = u * (0.75f + 0.25f * fab(u));
    c->mt[i][0] = (int8_t)(uu * 100); c->mt[i][1] = (int8_t)rnd(-75, 75); c->mt[i][2] = (int8_t)rnd(-60, 60);
  }
  c->free = true;
}

static void random_in_dish(float *x, float *y, float rmax) {
  float r = fsqrt(rnd(0, 1)) * rmax, t = rnd(0, TWO_PI_F);
  *x = CX + r * S * fcos(t);
  *y = CY + r * S * fsin(t);
}

static void scatter(int n) {
  s_ncells = n;
  for (int i = 0; i < n; i++) {
    float x, y;
    random_in_dish(&x, &y, 112);
    make_cell(&s_cells[i], BASE_L * S, BASE_W * S, x, y);
  }
}

// ---------------------------------------------------------------- layout
static const char *SEGS[10] = { "abcdef", "bc", "abged", "abgcd", "fgbc", "afgcd", "afgedc", "abc", "abcdefg", "abcdfg" };

static int seg_targets(const char *str, Target *T) {
  static const float xs[4] = { 42, 93, 167, 218 };
  const float w = 38, h = 84;
  int n = 0;
  for (int k = 0; k < 4; k++) {
    int d = str[k] - '0';
    if (d < 0 || d > 9) continue;
    float cx = xs[k], cy = 130;
    for (const char *q = SEGS[d]; *q; q++) {
      float x = cx, y = cy, a = 0, len = w;
      switch (*q) {
        case 'a': y = cy - h / 2; break;
        case 'b': x = cx + w / 2; y = cy - h / 4; a = HALF_PI_F; len = h / 2; break;
        case 'c': x = cx + w / 2; y = cy + h / 4; a = HALF_PI_F; len = h / 2; break;
        case 'd': y = cy + h / 2; break;
        case 'e': x = cx - w / 2; y = cy + h / 4; a = HALF_PI_F; len = h / 2; break;
        case 'f': x = cx - w / 2; y = cy - h / 4; a = HALF_PI_F; len = h / 2; break;
        default: break;  // g: middle
      }
      float j = ((k * 131 + *q * 977) % 200) / 100.0f - 1.0f;
      T[n].x = FX(x + j * 1.5f);
      T[n].y = FY(y - j);
      T[n].a = a + j * 0.09f;
      T[n].L = len * 1.3f * S;
      T[n].W = BASE_W * S;
      n++;
    }
  }
  return n;
}

static void go(Cell *c, float x, float y, float a, float L, float W, uint32_t now) {
  c->tx = x; c->ty = y; c->ta = a; c->tL = L; c->tW = W;
  float dx = x - c->x, dy = y - c->y, dist = fsqrt(dx * dx + dy * dy);
  if (dist < 0.5f && fab(wrapa(2 * (a - c->a))) < 0.01f) { c->anim = false; return; }
  float tr = fatan2(dy, dx);
  float d1 = dist / S;
  c->x0 = c->x; c->y0 = c->y; c->a0 = flip_near(c->a, tr); c->L0 = c->L; c->W0 = c->W;
  c->x1 = x; c->y1 = y; c->a1 = flip_near(a, tr); c->L1 = L; c->W1 = W;
  c->tr = tr;
  c->t0 = now + (uint32_t)rnd(0, 650);
  float dur = 900 + d1 * 10;
  c->dur = (uint32_t)(dur > 2600 ? 2600 : dur);
  float wob = d1 * 0.15f;
  c->wob = rnd(-1, 1) * (wob > 10 ? 10 : wob) * S;
  c->ms = d1 / 22 > 1 ? 1 : d1 / 22;
  c->tidy0 = c->tidy;
  c->tidy1 = c->free ? 0 : 1;
  c->anim = true;
}

// a spot for a spare cell, kept clear of the digit band: the whole cell,
// extensions included, must stay at least DIGIT_CLEAR above or below it
#define DIGIT_CLEAR 50.0f
static void free_spot(Cell *c, uint32_t now) {
  float t0 = fatan2(c->y - CY, c->x - CX), bx = CX, by = CY - 100 * S, ba = 0, bd = -1;
  float reach = (BASE_L * 0.9f * 0.6f + 10) * S;  // half length incl. filaments
  for (int i = 0; i < 24; i++) {
    // rim first, near where the cell is; once crowded, anywhere above or below
    float t = i < 10 ? t0 + rnd(-.8f, .8f) : rnd(-PI_F, PI_F);
    float st = fsin(t);
    if (fab(st) < 0.7f) t = st >= 0 ? rnd(0.8f, 2.34f) : rnd(-2.34f, -0.8f);
    float r = (i < 10 ? rnd(98, 116) : rnd(70, 116)) * S, x = CX + r * fcos(t), y = CY + r * fsin(t);
    float a = t + HALF_PI_F + rnd(-.5f, .5f);
    float gap = fab(y - CY) - DIGIT_CLEAR * S;
    if (gap < reach * fab(fsin(a))) {
      a = rnd(-.3f, .3f);  // lie flat along the digits instead
      if (gap < reach * fab(fsin(a)) + 3 * S) continue;
    }
    float d = 1e9f;
    for (int k = 0; k < s_ncells; k++) {
      Cell *o = &s_cells[k];
      if (o == c || o->dying || !o->free || !o->has_home) continue;
      float e = (o->hx - x) * (o->hx - x) + (o->hy - y) * (o->hy - y);
      if (e < d) d = e;
    }
    d += gap * gap * 0.25f;  // prefer spots further from the digits
    if (d > bd) { bd = d; bx = x; by = y; ba = a; }
  }
  c->free = true;
  c->has_home = true;
  c->hx = bx; c->hy = by; c->ha = ba;
  c->hL = BASE_L * 0.9f * S; c->hW = BASE_W * S;
  go(c, c->hx, c->hy, c->ha, c->hL, c->hW, now);
}

// greedy nearest matching of cells to segment targets
static void set_time(uint32_t now) {
  Target T[MAX_TARGETS];
  int nt = seg_targets(s_str, T);
  bool used_c[MAX_CELLS] = { 0 }, used_t[MAX_TARGETS] = { 0 };
  for (int it = 0; it < nt; it++) {
    float best = 1e12f;
    int bi = -1, bj = -1;
    for (int i = 0; i < s_ncells; i++) {
      if (used_c[i] || s_cells[i].dying) continue;
      for (int j = 0; j < nt; j++) {
        if (used_t[j]) continue;
        float dx = s_cells[i].x - T[j].x, dy = s_cells[i].y - T[j].y, d = dx * dx + dy * dy;
        if (d < best) { best = d; bi = i; bj = j; }
      }
    }
    if (bi < 0) break;
    used_c[bi] = used_t[bj] = true;
    Cell *c = &s_cells[bi];
    c->free = false;
    c->has_home = false;
    go(c, T[bj].x, T[bj].y, T[bj].a, T[bj].L, T[bj].W, now);
  }
  for (int i = 0; i < s_ncells; i++) {
    Cell *c = &s_cells[i];
    if (used_c[i] || c->dying || (c->free && c->has_home)) continue;
    free_spot(c, now);
  }
}

static int live_count(void) {
  int n = 0;
  for (int i = 0; i < s_ncells; i++) n += !s_cells[i].dying;
  return n;
}

static void save_pop(void) {
  Pop p = { live_count(), (int32_t)time(NULL) };
  persist_write_data(POP_KEY, &p, sizeof(p));
}

static void send_off(Cell *o, uint32_t now) {
  float t = fatan2(o->y - CY, o->x - CX), R = 175 * S;
  o->dying = true;
  o->dividing = false;
  go(o, CX + R * fcos(t), CY + R * fsin(t), t, o->L, o->W, now);
}

// tap: cells crawl to random spots, then re-form the time.
// passage (double tap): also cut the culture back to N_CELLS cells.
static void shuffle(uint32_t now, bool passage) {
  int extra = passage ? live_count() - N_CELLS : 0;
  for (int i = 0; i < s_ncells && extra > 0; i++)
    if (!s_cells[i].dying && s_cells[i].free) { send_off(&s_cells[i], now); extra--; }
  for (int i = 0; i < s_ncells && extra > 0; i++)
    if (!s_cells[i].dying) { send_off(&s_cells[i], now); extra--; }
  for (int i = 0; i < s_ncells; i++) {
    Cell *c = &s_cells[i];
    if (c->dying) continue;
    c->dividing = false;
    c->free = false;
    c->has_home = false;
    float x, y;
    random_in_dish(&x, &y, 112);
    go(c, x, y, rnd(0, PI_F), BASE_L * rnd(.8f, 1) * S, BASE_W * S, now);
  }
  s_reform = true;
  s_reform_at = now + 2900;
  save_pop();
}

// random division of ordinary cells; stops at confluence (MAX_CELLS)
static void maybe_divide(uint32_t now) {
  int n = s_ncells;
  for (int i = 0; i < n; i++) {
    Cell *c = &s_cells[i];
    if (c->dying || c->dividing) continue;
    if (s_ncells >= MAX_CELLS) break;
    if (rng_next() % 1000000u >= DIV_PPM) continue;
    c->dividing = true;
    c->div_t0 = now + (uint32_t)rnd(0, 1500);
  }
}

static void finish_division(Cell *c, uint32_t now) {
  if (s_ncells < MAX_CELLS) {
    float ax = fcos(c->a), ay = fsin(c->a);
    Cell *nc = &s_cells[s_ncells++];
    make_cell(nc, BASE_L * S, BASE_W * S, c->x + ax * 7 * S, c->y + ay * 7 * S);
    nc->a = c->a; nc->L = 13 * S; nc->W = 12 * S;
    free_spot(nc, now);
  }
  // the mother spreads out again where it was going
  float tx = c->tx, ty = c->ty, ta = c->ta, tL = c->tL, tW = c->tW;
  if (tL <= 0) { tx = c->x; ty = c->y; ta = c->a; tL = c->L; tW = c->W; }
  c->x -= fcos(c->a) * 7 * S; c->y -= fsin(c->a) * 7 * S;
  c->L = 13 * S; c->W = 12 * S; c->m = 0;
  go(c, tx, ty, ta, tL, tW, now);
  save_pop();
}

static GPoint colon_pt(int k) { return GPoint((int16_t)CX, (int16_t)(CY + (k ? 14 : -14) * S)); }
static float colon_ang(int k) { return k ? HALF_PI_F : -HALF_PI_F; }

static void divide(uint32_t now) {
  s_mit.active = true;
  s_mit.spawned = false;
  s_mit.k = s_which;
  s_mit.t0 = now;
  s_mit.dur = 3400;
  s_which ^= 1;
}

// ---------------------------------------------------------------- step
static bool step(uint32_t now) {
  bool busy = false;
  if (s_reform) {
    busy = true;
    if ((int32_t)(now - s_reform_at) >= 0) { s_reform = false; set_time(now); }
  }
  if (s_mit.active) {
    busy = true;
    float u = clampf((int32_t)(now - s_mit.t0) / (float)s_mit.dur, 0, 1);
    if (u >= 0.72f && !s_mit.spawned) {
      s_mit.spawned = true;
      // retire one spare cell off the edge, then the daughter becomes a new spare
      int spares[MAX_CELLS], ns = 0;
      for (int i = 0; i < s_ncells; i++)
        if (s_cells[i].free && s_cells[i].has_home && !s_cells[i].dying) spares[ns++] = i;
      if (ns) send_off(&s_cells[spares[rng_next() % ns]], now);
      if (s_ncells < MAX_CELLS) {
        GPoint cp = colon_pt(s_mit.k);
        float ang = colon_ang(s_mit.k);
        Cell *nc = &s_cells[s_ncells++];
        make_cell(nc, BASE_L * S, BASE_W * S, cp.x + fcos(ang) * 7 * S, cp.y + fsin(ang) * 7 * S);
        nc->a = ang; nc->L = 13 * S; nc->W = 12 * S;
        free_spot(nc, now);
      }
    }
    if (u >= 1) s_mit.active = false;
  }
  for (int i = 0; i < s_ncells; i++) {
    Cell *c = &s_cells[i];
    if (!c->dividing) continue;
    busy = true;
    if ((int32_t)(now - c->div_t0) >= DIV_MS) { c->dividing = false; finish_division(c, now); }
  }
  for (int i = 0; i < s_ncells; i++) {
    Cell *c = &s_cells[i];
    if (!c->anim) continue;
    busy = true;
    float u = clampf((int32_t)(now - c->t0) / (float)c->dur, 0, 1);
    float m = smooth(0, .22f, u) * (1 - smooth(.78f, 1, u)) * c->ms, v = smooth(.12f, .88f, u);
    float px = -fsin(c->tr), py = fcos(c->tr), w = c->wob * fsin(PI_F * v);
    c->x = lerpf(c->x0, c->x1, v) + px * w;
    c->y = lerpf(c->y0, c->y1, v) + py * w;
    c->a = u < .5f ? alerp(c->a0, c->tr, smooth(0, .22f, u)) : alerp(c->tr, c->a1, smooth(.78f, 1, u));
    c->L = lerpf(c->L0, c->L1, v) * (1 - 0.28f * m);
    c->W = lerpf(c->W0, c->W1, v) * (1 + 0.35f * m);
    c->m = m;
    c->tidy = lerpf(c->tidy0, c->tidy1, v);
    if (u >= 1) {
      c->anim = false; c->m = 0;
      c->x = c->x1; c->y = c->y1; c->a = c->a1; c->L = c->L1; c->W = c->W1; c->tidy = c->tidy1;
    }
  }
  // drop cells that finished leaving the dish
  int w = 0;
  for (int i = 0; i < s_ncells; i++) {
    if (s_cells[i].dying && !s_cells[i].anim) continue;
    if (w != i) s_cells[w] = s_cells[i];
    w++;
  }
  s_ncells = w;
  return busy;
}

// ---------------------------------------------------------------- drawing
static void path(GContext *ctx, GPoint *pts, int n, bool fill) {
  GPath p = { .num_points = n, .points = pts, .rotation = 0, .offset = GPointZero };
  if (fill) gpath_draw_filled(ctx, &p);
  else gpath_draw_outline(ctx, &p);
}

static inline GPoint gp(float x, float y) { return GPoint((int16_t)(x + 0.5f), (int16_t)(y + 0.5f)); }

static void draw_cell(GContext *ctx, Cell *c) {
  float ca = fcos(c->a), sa = fsin(c->a);
  float td = c->tidy, L = c->L * c->lk, W = c->W * c->wk * (1 - 0.2f * td), m = c->m;
#define T(lx, ly) gp(c->x + (lx) * ca - (ly) * sa, c->y + (lx) * sa + (ly) * ca)
  GPoint polys[MAX_PROCS][18];
  int npoly = 0;
  GPoint la[MAX_PROCS * 4], lb[MAX_PROCS * 4];
  int nl = 0;
  for (int pi = 0; pi < c->np; pi++) {
    Proc *p = &c->procs[pi];
    float len = L / 2 * p->lenK, hb = W / 2 * p->hbK, fan = 0;
    if (p->role == ROLE_FRONT) { len = lerpf(len, L * 0.34f, m); hb = lerpf(hb, W * 0.85f, m); fan = m; }
    else if (p->role == ROLE_REAR) { len *= 1 + 0.15f * m; hb *= 1 - 0.4f * m; }
    else { len *= (1 - m) * (1 - 0.5f * td); hb *= 1 - m; }
    if (len < 2 * S) continue;
    float da = fcos(p->ang), db = fsin(p->ang), nx = -db, ny = da;
    GPoint *pp = polys[npoly++];
    for (int i = 0; i <= 8; i++) {
      float t = i / 8.0f;
      float w = hb * lerpf(s_taper[p->kidx][i], s_fan[i], fan) + 0.5f;
      float bo = p->bend * s_sinpi[i] * len * 0.12f;
      float px = da * len * t + nx * bo, py = db * len * t + ny * bo;
      pp[i] = T(px + nx * w, py + ny * w);
      pp[17 - i] = T(px - nx * w, py - ny * w);
    }
    float tx = da * len, ty = db * len, q = 1 - m;
    if (p->fil * q > 1) {
      float fa = p->ang + p->filA, fl = p->fil * q * (1 - 0.5f * td) * S;
      la[nl] = T(tx, ty); lb[nl++] = T(tx + fcos(fa) * fl, ty + fsin(fa) * fl);
    }
    if (m < .5f) {
      for (int f = 0; f < p->fray; f++) {
        float fa = p->ang + (f - (p->fray - 1) / 2.0f) * 0.65f + fsin(p->fs + f) * 0.2f;
        float fl = (2 + (f * 3 + (int)p->fs) % 3) * S;
        la[nl] = T(tx, ty); lb[nl++] = T(tx + fcos(fa) * fl, ty + fsin(fa) * fl);
      }
    }
  }
  float brx = L * 0.16f * c->bodyK, bry = W / 2 * (1 + 0.3f * m);
  if (brx < 3 * S) brx = 3 * S;
  brx *= 1 + 0.2f * m;
  GPoint body[12];
  for (int j = 0; j < 12; j++) body[j] = T(brx * s_ecos[j], bry * s_esin[j]);

  // outlines first, fills on top: only the outer edge of the union shows
  graphics_context_set_stroke_color(ctx, P.line);
  graphics_context_set_stroke_width(ctx, 1);
  for (int i = 0; i < nl; i++) graphics_draw_line(ctx, la[i], lb[i]);
  graphics_context_set_stroke_width(ctx, 2);
  path(ctx, body, 12, false);
  for (int i = 0; i < npoly; i++) path(ctx, polys[i], 18, false);
  graphics_context_set_fill_color(ctx, P.body);
  path(ctx, body, 12, true);
  for (int i = 0; i < npoly; i++) path(ctx, polys[i], 18, true);

  // mitochondria
  if (P.mito_on) {
    graphics_context_set_stroke_color(ctx, P.mito);
    graphics_context_set_stroke_width(ctx, 1);
    float mu = brx + c->L * 0.12f;
    for (int i = 0; i < c->nmt; i++) {
      float u = c->mt[i][0] / 100.0f, v = c->mt[i][1] / 100.0f, ja = c->mt[i][2] / 100.0f;
      float lx = u * mu, ly = v * bry * (1 - fab(u) * 0.45f);
      float dx = fcos(ja) * 1.3f * S, dy = fsin(ja) * 1.3f * S;
      graphics_draw_line(ctx, T(lx - dx, ly - dy), T(lx + dx, ly + dy));
    }
  }

  // nucleus
  float ns = lerpf(c->noff, -0.3f, m) * c->L / 2;
  float ncx = ns, rx = c->L * 0.13f * c->nk, ry = rx * c->nar;
  if (ry > bry * 0.72f) ry = bry * 0.72f;
  if (rx < 2.4f * S) rx = 2.4f * S;
  if (ry < 1.6f * S) ry = 1.6f * S;
  if (rx > 3 * S) {
    GPoint nuc[12];
    for (int j = 0; j < 12; j++) nuc[j] = T(ncx + rx * s_ecos[j], ry * s_esin[j]);
    graphics_context_set_fill_color(ctx, P.nf);
    path(ctx, nuc, 12, true);
    graphics_context_set_stroke_color(ctx, P.nl);
    graphics_context_set_stroke_width(ctx, 1);
    path(ctx, nuc, 12, false);
  }
  static const float NO[3][3] = { { 0, 0, 0 }, { -0.35f, 0.3f, 0 }, { -0.4f, 0.05f, 0.4f } };
  graphics_context_set_fill_color(ctx, P.dot);
  for (int i = 0; i < c->nn; i++) {
    float f = NO[c->nn - 1][i];
    graphics_fill_circle(ctx, T(ncx + rx * f, f > 0 ? 0.5f : -0.5f), 1);
  }
  if (!P.mito_on && rx > 3 * S) {
    graphics_context_set_stroke_color(ctx, P.gr);
    for (int i = 0; i < c->ngr; i++) {
      float u = c->gr[i][0] / 100.0f, v = c->gr[i][1] / 100.0f;
      float dx = (rx + (1.5f + fab(u) * 3) * S) * (u > 0 ? 1 : -1);
      graphics_draw_pixel(ctx, T(ncx + dx, v * ry * 1.2f));
    }
  }
#undef T
}

// rounded mitotic cell: u 0 = metaphase ... 1 = split; half = only the daughter that stays
static void draw_round(GContext *ctx, GPoint ctr, float ang, float u, bool half) {
  float grow = smooth(0, .3f, u), sep = smooth(.3f, .68f, u), back = half ? smooth(.72f, 1, u) : 0;
  float r0 = (6.5f + grow * 1.2f) * S, rd = lerpf(r0, r0 * 0.8f, sep), d = sep * rd * 2.05f;
  float ax = fcos(ang), ay = fsin(ang);
  float off[2], rr[2];
  int n;
  if (half) { n = 1; off[0] = -d / 2 * (1 - back); rr[0] = lerpf(rd, 6.5f * S, back); }
  else { n = 2; off[0] = -d / 2; off[1] = d / 2; rr[0] = rr[1] = rd; }
  GPoint pc[2];
  for (int i = 0; i < n; i++) pc[i] = gp(ctr.x + ax * off[i], ctr.y + ay * off[i]);
  graphics_context_set_fill_color(ctx, P.line);
  for (int i = 0; i < n; i++) graphics_fill_circle(ctx, pc[i], (uint16_t)(rr[i] + 1));
  graphics_context_set_fill_color(ctx, P.rnd);
  for (int i = 0; i < n; i++) graphics_fill_circle(ctx, pc[i], (uint16_t)(rr[i] - 0.5f));
  if (P.mito_on) {
    graphics_context_set_stroke_color(ctx, P.mito);
    for (int i = 0; i < n; i++)
      for (int k = 0; k < 7; k++) {
        float t = k * 0.9f;
        graphics_draw_pixel(ctx, gp(pc[i].x + fcos(t) * (rr[i] - 2.2f * S), pc[i].y + fsin(t) * (rr[i] - 2.2f * S)));
      }
  }
  // chromosomes: bars perpendicular to the division axis
  float px = -ay, py = ax;
  graphics_context_set_stroke_color(ctx, P.chr);
  graphics_context_set_stroke_width(ctx, 2);
  if (half || sep < 0.05f) {
    float h = 3.2f * S;
    GPoint c0 = pc[0];
    graphics_draw_line(ctx, gp(c0.x - px * h, c0.y - py * h), gp(c0.x + px * h, c0.y + py * h));
  } else {
    float o = lerpf(0, d / 2 + rd * 0.1f, smooth(.3f, .6f, u)), h = 3 * (1 - sep * 0.3f) * S;
    for (int sgn = -1; sgn <= 1; sgn += 2) {
      float bx = ctr.x + ax * o * sgn, by = ctr.y + ay * o * sgn;
      graphics_draw_line(ctx, gp(bx - px * h, by - py * h), gp(bx + px * h, by + py * h));
    }
  }
}

static void update_proc(Layer *layer, GContext *ctx) {
  GRect b = layer_get_bounds(layer);
  graphics_context_set_antialiased(ctx, true);
  graphics_context_set_fill_color(ctx, P.bg);
  graphics_fill_rect(ctx, b, 0, GCornerNone);
  graphics_context_set_stroke_color(ctx, P.deb);
  for (int i = 0; i < N_DEBRIS; i++) {
    graphics_draw_pixel(ctx, s_debris[i]);
    if (s_debris_sz[i] > 1) graphics_draw_pixel(ctx, GPoint(s_debris[i].x + 1, s_debris[i].y));
  }
  uint32_t now = now_ms();
  // spare cells underneath, settled cells, then moving cells on top
  for (int pass = 0; pass < 3; pass++)
    for (int i = 0; i < s_ncells; i++) {
      Cell *c = &s_cells[i];
      int cls = c->anim || c->dividing ? 2 : (c->free ? 0 : 1);
      if (cls != pass) continue;
      if (c->dividing && (int32_t)(now - c->div_t0) >= 0) {
        // round up, then split along the cell's long axis
        float p = clampf((int32_t)(now - c->div_t0) / (float)DIV_MS, 0, 1);
        if (p < 0.2f) {
          float L = c->L, W = c->W, k = p / 0.2f;
          c->L = lerpf(L, 13 * S, k); c->W = lerpf(W, 12 * S, k);
          draw_cell(ctx, c);
          c->L = L; c->W = W;
        } else {
          draw_round(ctx, gp(c->x, c->y), c->a, (p - 0.2f) / 0.8f * 0.72f, false);
        }
      } else {
        draw_cell(ctx, c);
      }
    }
  for (int k = 0; k < 2; k++) {
    if (s_mit.active && s_mit.k == k) {
      float u = clampf((int32_t)(now - s_mit.t0) / (float)s_mit.dur, 0, 1);
      draw_round(ctx, colon_pt(k), colon_ang(k), u, u >= 0.72f);
    } else {
      draw_round(ctx, colon_pt(k), colon_ang(k), 0, false);
    }
  }
#if defined(PBL_ROUND)
  graphics_context_set_stroke_color(ctx, GColorDarkGray);
  graphics_context_set_stroke_width(ctx, 3);
  graphics_draw_circle(ctx, GPoint((int16_t)CX, (int16_t)CY), (uint16_t)(b.size.w / 2 - 1));
#endif
}

// ---------------------------------------------------------------- loop
static void frame(void *data) {
  s_timer = NULL;
  bool busy = step(now_ms());
  layer_mark_dirty(s_layer);
  if (busy) s_timer = app_timer_register(FRAME_MS, frame, NULL);
}
static void kick(void) {
  if (!s_timer) s_timer = app_timer_register(FRAME_MS, frame, NULL);
}

static void tick_handler(struct tm *t, TimeUnits changed) {
  char buf[5];
  strftime(buf, sizeof(buf), "%H%M", t);
  bool hour = buf[0] != s_str[0] || buf[1] != s_str[1];
  memcpy(s_str, buf, 4);
  uint32_t now = now_ms();
  set_time(now);
  if (hour && (changed & HOUR_UNIT)) divide(now);
  maybe_divide(now);
  kick();
}

static uint32_t s_last_tap;
static void tap_handler(AccelAxisType axis, int32_t direction) {
  uint32_t now = now_ms();
  bool double_tap = s_last_tap && now - s_last_tap < 1500;
  s_last_tap = double_tap ? 0 : now;
  shuffle(now, double_tap);
  kick();
}

// ---------------------------------------------------------------- settings
static void load_settings(void) {
  if (persist_exists(SETTINGS_KEY)) persist_read_data(SETTINGS_KEY, &s_set, sizeof(s_set));
  build_palette();
}

static void inbox(DictionaryIterator *it, void *ctx) {
  Tuple *t;
  if ((t = dict_find(it, MESSAGE_KEY_NucOn))) s_set.nuc_on = t->value->int32 != 0;
  if ((t = dict_find(it, MESSAGE_KEY_BodyOn))) s_set.body_on = t->value->int32 != 0;
  if ((t = dict_find(it, MESSAGE_KEY_MitoOn))) s_set.mito_on = t->value->int32 != 0;
  if ((t = dict_find(it, MESSAGE_KEY_NucColor))) s_set.nuc = (uint32_t)t->value->int32;
  if ((t = dict_find(it, MESSAGE_KEY_BodyColor))) s_set.body = (uint32_t)t->value->int32;
  if ((t = dict_find(it, MESSAGE_KEY_MitoColor))) s_set.mito = (uint32_t)t->value->int32;
  persist_write_data(SETTINGS_KEY, &s_set, sizeof(s_set));
  build_palette();
  layer_mark_dirty(s_layer);
}

// ---------------------------------------------------------------- app
static void window_load(Window *w) {
  Layer *root = window_get_root_layer(w);
  GRect b = layer_get_bounds(root);
  s_layer = layer_create(b);
  layer_set_update_proc(s_layer, update_proc);
  layer_add_child(root, s_layer);

  float mind = b.size.w < b.size.h ? b.size.w : b.size.h;
  S = mind / 260.0f;
  CX = b.size.w / 2.0f;
  CY = b.size.h / 2.0f;
  for (int i = 0; i < N_DEBRIS; i++) {
    float x, y;
    random_in_dish(&x, &y, 124);
    s_debris[i] = gp(x, y);
    s_debris_sz[i] = chance(.25f) ? 2 : 1;
  }
  // restore the culture size, grown by the time the face was away
  int n = N_CELLS;
  Pop p;
  if (persist_exists(POP_KEY) && persist_read_data(POP_KEY, &p, sizeof(p)) == (int)sizeof(p)) {
    n = p.n;
    int32_t days_x100 = ((int32_t)time(NULL) - p.t) / 864;
    for (int32_t d = days_x100; d >= 100 && n < MAX_CELLS; d -= 100) n *= 2;  // whole days
    if (n > MAX_CELLS) n = MAX_CELLS;
    if (n < N_CELLS) n = N_CELLS;
  }
  scatter(n);
  time_t tt = time(NULL);
  struct tm *t = localtime(&tt);
  strftime(s_str, sizeof(s_str), "%H%M", t);
  set_time(now_ms());
  kick();
}

static void window_unload(Window *w) {
  if (s_timer) { app_timer_cancel(s_timer); s_timer = NULL; }
  layer_destroy(s_layer);
}

static void init(void) {
  s_rng ^= (uint32_t)time(NULL) * 2654435761u;
  if (!s_rng) s_rng = 1;
  init_tables();
  load_settings();
  s_window = window_create();
  window_set_window_handlers(s_window, (WindowHandlers){ .load = window_load, .unload = window_unload });
  window_stack_push(s_window, true);
  tick_timer_service_subscribe(MINUTE_UNIT, tick_handler);
  accel_tap_service_subscribe(tap_handler);
  app_message_register_inbox_received(inbox);
  app_message_open(256, 64);
}

static void deinit(void) {
  save_pop();
  tick_timer_service_unsubscribe();
  accel_tap_service_unsubscribe();
  window_destroy(s_window);
}

int main(void) {
  init();
  app_event_loop();
  deinit();
}
