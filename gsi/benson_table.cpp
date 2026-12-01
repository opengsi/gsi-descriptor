// Benson 그룹 가법 생성열 표 — 원자별 그룹 기여(`atom_delta`) 와 고리
// 보정(`ring_delta`).
//
// 원자 하나는 원자 번호 `z` → 타입 코드 `code` → 이웃 코드의 곱 `prod`
// 순으로 갈라 내려가 값 하나에 닿는다. `key` 는 지금 갈라 보는 값이고,
// `hit` 은 여러 갈래가 함께 끝나는 곳(`*_tail_*`) 으로 넘기는 조건이다.
// 값은 2014 출력과 끝자리까지 맞으므로 고친 뒤에는 `verify.py` 로 확인한다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "benson_table.h"

#include <cmath>

namespace gsi {
namespace benson_table {

static double atom_tail_a(int z, int code, int prod, int type_code, int key, bool hit);

static double atom_tail_b(int z, int code, int prod, int type_code, int key, bool hit);



// 여러 갈래가 함께 끝나는 곳
static double atom_tail_a(int z, int code, int prod, int type_code, int key, bool hit) {
  (void)z; (void)code; (void)prod; (void)type_code; (void)key; (void)hit;
  if (!hit) {
    return NAN;
  }
  return -18.6;
}

// 여러 갈래가 함께 끝나는 곳
static double atom_tail_b(int z, int code, int prod, int type_code, int key, bool hit) {
  (void)z; (void)code; (void)prod; (void)type_code; (void)key; (void)hit;
  if (hit) {
    return -14.9;
  }
  return NAN;
}

// 원자 하나의 Benson 그룹 기여. 표에 없으면 NAN.
double atom_delta(int z, int code, int prod, int type_code) {
  int key = prod;
  bool hit = false;
  {
    const int _s1 = z;
    do {
      if (_s1 == 5) {
        key = code;
        if (key != 0x67) {
          if ((key == 0x6b) && (prod == 8)) {
            return -208.7;
          }
          return NAN;
        }
        key = prod;
        if (key < 0x273c) {
          if (key == 0x273b) {
            return -192.9;
          }
          else if (key < 0x10d) {
            if (key == 0x10c) {
              return -26.9;
            }
            else if (key == 8) {
              return 0.9;
            }
            else if (key == 0xd4) {
              return 29.3;
            }
            else {
              if (key != 0xf4) {
                return NAN;
              }
              return -42.7;
            }
          }
          else if (key == 0x11c) {
            return -8.9;
          }
          else if (key == 0xaf9) {
            return 19.9;
          }
          else {
            if (key != 0x1b32) {
              return NAN;
            }
            return -187.9;
          }
        }
        else if (key < 0x2458e) {
          if ((key == 0x2458d) || (key == 0x5f45)) {
            return 24.4;
          }
          else if (key == 0xc865) {
            return -23.8;
          }
          else {
            if (key != 0x1a585) {
              return NAN;
            }
            return -67.9;
          }
        }
        else if (key == 0x29d55) {
          return -19.7;
        }
        else {
          if (key != 0x3025d) {
            if (key != 0xac1c9) {
              return NAN;
            }
            return 24.4;
          }
          return -61.2;
        }
        break;
      }
      else if (_s1 == 6) {
        {
          const int _s4 = code;
          do {
            if (_s4 == 2) {
              key = prod;
              if (0x105 < key) {
                if (0x20a < key) {
                  if (key < 0x30e) {
                    if (key == 0x30d) {
                      return 8.4;
                    }
                    else {
                      {
                        const int _s11 = key;
                        do {
                          if (_s11 == 0x20f || _s11 == 0x275 || _s11 == 0x2c9) {
                            return -5.0;
                          }
                          else if (_s11 == 0x216) {
                            return -2.95;
                          }
                          else if (_s11 == 0x218) {
                            return -2.0;
                            break;
                          }
                          else if (_s11 == 0x238) {
                            return 12.8;
                            break;
                          }
                          else if (_s11 == 0x247) {
                            return -8.1;
                          }
                          else if (_s11 == 0x274) {
                            return 3.6;
                          }
                          else if (_s11 == 0x27c) {
                            return 13.0;
                          }
                          else if (_s11 == 0x27e) {
                            return -5.2;
                          }
                          else if (_s11 == 0x2c8) {
                            return -0.29;
                            break;
                          }
                          else if (_s11 == 0x2e1) {
                            return -6.9;
                          }
                          else if (_s11 == 0x2e6) {
                            return -6.5;
                          }
                          else if (_s11 == 0x2ec) {
                            return 1.4;
                          }
                          else if (_s11 == 0x306) {
                            return -16.5;
                          }
                          else if (_s11 == 0x308) {
                            return -3.05;
                          }
                          else {
                            return NAN;
                          }
                        } while (0);
                      }
                    }
                  }
                  else {
                    if (0x457 < key) {
                      if (key < 0x1b33) {
                        if (key == 0x1b32) {
                          return -116.8;
                        }
                        else {
                          if (key < 0x9d5) {
                            if (key == 0x9d4) {
                              return 1.4;
                            }
                            else {
                              if (key < 0x6b6) {
                                if (key != 0x6b5) {
                                  if (key < 0x5cd) {
                                    if (key == 0x5cc) {
                                      return -6.5;
                                    }
                                    {
                                      const int _s18 = key;
                                      do {
                                        if (_s18 == 0x484) {
                                          return 1.6;
                                        }
                                        else if (_s18 == 0x489) {
                                          return -16.5;
                                        }
                                        else if (_s18 == 0x48e) {
                                          return -8.1;
                                        }
                                        else if (_s18 == 0x4af) {
                                          return -7.77;
                                          break;
                                        }
                                        else if (_s18 == 0x4fc) {
                                          return -3.2;
                                        }
                                        else if (_s18 == 0x533) {
                                          return -1.0;
                                        }
                                        else {
                                          return NAN;
                                        }
                                      } while (0);
                                    }
                                    break;
                                  }
                                  if (key != 0x5e9) {
                                    if (key == 0x601) {
                                      return -12.1;
                                    }
                                    if (key != 0x671) {
                                      if (key != 0x692) {
                                        if (key == 0x693) {
                                          return 1.4;
                                        }
                                        return NAN;
                                      }
                                      return 70.0;
                                      break;
                                    }
                                  }
                                }
                                return -5.2;
                              }
                              if (key < 0x81b) {
                                if (key == 0x81a) {
                                  return -22.0;
                                }
                                else {
                                  {
                                    const int _s17 = key;
                                    do {
                                      if (_s17 == 0x6c6) {
                                        return 1.6;
                                        break;
                                      }
                                      else if (_s17 == 0x6d5) {
                                        return -4.8;
                                      }
                                      else if (_s17 == 0x70a) {
                                        return -4.5;
                                      }
                                      else if (_s17 == 0x764) {
                                        return -16.5;
                                      }
                                      else if (_s17 == 0x7a6) {
                                        return -0.98;
                                      }
                                      else if (_s17 == 0x7b4) {
                                        return 1.4;
                                      }
                                      else {
                                        return NAN;
                                      }
                                    } while (0);
                                  }
                                }
                              }
                              else {
                                if (key == 0x83c) {
                                  return 1.4;
                                }
                                if ((key == 0x856) || (key == 0x8ae)) {
                                  return -0.98;
                                  break;
                                }
                                if (key == 0x91c) {
                                  return -4.2;
                                }
                                else {
                                  if (key != 0x9be) {
                                    return NAN;
                                  }
                                  return -2.39;
                                }
                              }
                            }
                            break;
                          }
                          if (key < 0xe73) {
                            if (key != 0xe72) {
                              if (key < 0xbd3) {
                                if (key == 0xbd2) {
                                  return -1.7;
                                }
                                if (key < 0xab3) {
                                  if (key == 0xab2) {
                                    return 4.78;
                                  }
                                  else {
                                    if (key == 0xa29) {
                                      return 1.6;
                                    }
                                    if (key == 0xa66) {
                                      return 4.3;
                                    }
                                    else {
                                      if (key != 0xa6a) {
                                        return NAN;
                                      }
                                      return 4.47;
                                    }
                                  }
                                }
                                if (key == 0xaf9) {
                                  return -16.7;
                                }
                                if (key == 0xb37) {
                                  return -3.2;
                                }
                              }
                              else {
                                if ((key == 0xce2) || (key == 0xd6a)) {
                                  return -1.7;
                                  break;
                                }
                                if (key == 0xdaa) {
                                  return -4.7;
                                }
                                if (key == 0xdb5) {
                                  return -5.2;
                                }
                                if (key == 0xe14) {
                                  return -6.6;
                                }
                              }
                              return NAN;
                            }
                            return -14.9;
                          }
                          else if (key < 0x15ac) {
                            if (key == 0x15ab) {
                              return -14.9;
                            }
                            if (key == 0xeb3) {
                              return 3.8;
                            }
                            else {
                              if (key == 0x1012) {
                                return 1.4;
                              }
                              if (key == 0x10a1) {
                                return -16.5;
                              }
                              if (key == 0x152f) {
                                return -1.7;
                              }
                              if (key != 0x1580) {
                                return NAN;
                              }
                              return -10.82;
                            }
                          }
                          else {
                            if (key == 0x15f2) {
                              return -15.8;
                            }
                            if (key == 0x181b) {
                              return 1.4;
                            }
                            else {
                              if (key == 0x18d6) {
                                return 1.6;
                              }
                              if (key == 0x190d) {
                                return -14.8;
                              }
                              else {
                                if (key != 0x1942) {
                                  return NAN;
                                }
                                return -21.6;
                              }
                            }
                          }
                        }
                      }
                      else if (key < 0xdf92) {
                        if (key == 0xdf91) {
                          return -16.5;
                        }
                        else if (key < 0x2ddc) {
                          if (key == 0x2ddb) {
                            return -16.5;
                          }
                          if (key < 0x2313) {
                            if (key == 0x2312) {
                              return 1.0;
                            }
                            else if (key < 0x1ef2) {
                              if (key == 0x1ef1) {
                                return -6.0;
                              }
                              if (key == 0x1b6a) {
                                return -3.2;
                              }
                              if (key == 0x1c1e) {
                                return -64.9;
                              }
                              else {
                                if (key != 0x1d12) {
                                  return NAN;
                                }
                                return -17.9;
                              }
                            }
                            else {
                              if (key != 0x1fee) {
                                if (key == 0x20eb) {
                                  return -0.3;
                                }
                                return NAN;
                              }
                              return -6.4;
                            }
                          }
                          else {
                            if (key == 0x2541) {
                              return 1.6;
                            }
                            if (key != 0x2762) {
                              if (key != 0x28a6) {
                                if (key != 0x291f) {
                                  hit = key == 0x2be4;
                                  return atom_tail_a(z, code, prod, type_code, key, hit);
                                }
                                return -3.2;
                              }
                              return -16.5;
                            }
                            return 26.0;
                          }
                        }
                        else if (key < 0x5864) {
                          if (key == 0x5863) {
                            return 1.4;
                          }
                          if (0x3a24 < key) {
                            if (key != 0x3cf9) {
                              hit = key == 0x4f73;
                              return atom_tail_b(z, code, prod, type_code, key, hit);
                            }
                            return -16.5;
                          }
                          if (key == 0x3a24) {
                            return -21.4;
                          }
                          else if (key == 0x321a) {
                            return -0.7;
                          }
                          else if (key == 0x3664) {
                            return -105.0;
                          }
                          else {
                            if (key != 0x3931) {
                              return NAN;
                            }
                            return 7.32;
                          }
                        }
                        else if (key == 0x5f45) {
                          return -14.12;
                        }
                        else if (key == 0x8899) {
                          return 1.6;
                        }
                        else {
                          if (key != 0x8d43) {
                            if (key == 0x96c7) {
                              return -3.2;
                            }
                            hit = key == 0xd175;
                            if (hit) {
                              return -14.9;
                            }
                            return NAN;
                          }
                          return 97.52;
                        }
                      }
                      else if (key < 0x67aeb) {
                        if (key == 0x67aea) {
                          return -110.3;
                        }
                        else if (key < 0x1992d) {
                          if (key == 0x1992c) {
                            return 12.12;
                          }
                          else if (key < 0xf71a) {
                            if (key == 0xf719) {
                              return -12.0;
                            }
                            if (key == 0xdfe7) {
                              return -12.69;
                            }
                            else {
                              if (key == 0xe905) {
                                return -3.2;
                              }
                              hit = key == 0xf166;
                              if (!hit) {
                                return NAN;
                              }
                              return -18.6;
                            }
                          }
                          else {
                            if (key != 0x1138f) {
                              if (key == 0x13693) {
                                return -16.5;
                              }
                              return NAN;
                            }
                            return -17.2;
                          }
                        }
                        else if (key == 0x2458d) {
                          return -26.1;
                        }
                        else if (key == 0x26d26) {
                          return -14.7;
                        }
                        else if (key == 0x32243) {
                          return -158.4;
                        }
                        else {
                          if (key != 0x35446) {
                            if (key == 0x48b1a) {
                              return -26.0;
                            }
                            return NAN;
                          }
                          return -46.8;
                        }
                      }
                      else if (key < 0x92db7) {
                        if (key == 0x92db6) {
                          return 12.8;
                        }
                        if (key == 0x6b326) {
                          return -62.0;
                        }
                        else if (key == 0x6ed4a) {
                          return -18.0;
                        }
                        else if (key == 0x71e16) {
                          return -94.3;
                        }
                        else if (key == 0x75bda) {
                          return -62.6;
                        }
                        else {
                          if (key != 0x78ade) {
                            return NAN;
                          }
                          return -82.6;
                        }
                      }
                      else {
                        if (key == 0x124f81) {
                          return -66.2;
                          break;
                        }
                        if (key == 0x2278e1) {
                          return -162.7;
                        }
                        else if (key == 0x3ae0f5) {
                          return -11.8;
                        }
                        else if (key == 0x5ae197) {
                          return -161.2;
                        }
                        else {
                          if (key != 0x786631) {
                            return NAN;
                          }
                          return -38.6;
                        }
                      }
                    }
                    if (key == 0x457) {
                      return -5.54;
                    }
                    else {
                      {
                        const int _s11 = key;
                        do {
                          if (_s11 == 0x30f) {
                            return -3.2;
                          }
                          else if (_s11 == 0x321) {
                            return -2.95;
                          }
                          else if (_s11 == 0x328) {
                            return -0.61;
                            break;
                          }
                          else if (_s11 == 0x349 || _s11 == 899 || _s11 == 0x3c1) {
                            return -12.1;
                            break;
                          }
                          else if (_s11 == 0x368) {
                            return 8.16;
                            break;
                          }
                          else if (_s11 == 0x385) {
                            return -5.0;
                          }
                          else if (_s11 == 0x3bd) {
                            return -5.2;
                          }
                          else if (_s11 == 0x3d3) {
                            return -4.73;
                            break;
                          }
                          else if (_s11 == 0x40d) {
                            return -10.2;
                          }
                          else {
                            return NAN;
                          }
                        } while (0);
                      }
                    }
                  }
                  break;
                }
                if (key == 0x20a) {
                  return -3.2;
                }
                {
                  const int _s8 = key;
                  do {
                    if (_s8 == 0x10b) {
                      return -6.33;
                      break;
                    }
                    else if (_s8 == 0x10c) {
                      return -3.4;
                    }
                    else if (_s8 == 0x116) {
                      return -0.3;
                    }
                    else if (_s8 == 0x117 || _s8 == 0x196) {
                      return -5.2;
                    }
                    else if (_s8 == 0x11c) {
                      return 10.5;
                      break;
                    }
                    else if (_s8 == 0x121) {
                      return -7.6;
                      break;
                    }
                    else if (_s8 == 0x123) {
                      return -7.35;
                      break;
                    }
                    else if (_s8 == 0x128) {
                      return -1.5;
                      break;
                    }
                    else if (_s8 == 0x12a) {
                      return 0.7;
                      break;
                    }
                    else if (_s8 == 0x12e) {
                      return -7.7;
                      break;
                    }
                    else if (_s8 == 0x12f) {
                      return -7.14;
                      break;
                    }
                    else if (_s8 == 0x132 || _s8 == 0x1cb) {
                      return 1.4;
                    }
                    else if (_s8 == 0x13a) {
                      return -2.7;
                      break;
                    }
                    else if (_s8 == 0x13e || _s8 == 0x173) {
                      return -6.5;
                      break;
                    }
                    else if (_s8 == 0x13f || _s8 == 0x155 || _s8 == 0x1a8) {
                      return -6.6;
                    }
                    else if (_s8 == 0x146) {
                      return 22.2;
                    }
                    else if (_s8 == 0x148) {
                      return 23.2;
                      break;
                    }
                    else if (_s8 == 0x158 || _s8 == 0x204) {
                      return -16.5;
                    }
                    else if (_s8 == 0x15c) {
                      return -3.2;
                    }
                    else if (_s8 == 0x164) {
                      return -2.95;
                      break;
                    }
                    else if (_s8 == 0x176) {
                      return -1.7;
                    }
                    else if (_s8 == 0x194) {
                      return -2.62;
                      break;
                    }
                    else if (_s8 == 0x19c) {
                      return 1.1;
                      break;
                    }
                    else if (_s8 == 0x1b4) {
                      return 3.38;
                      break;
                    }
                    else if (_s8 == 0x1d8) {
                      return -48.5;
                      break;
                    }
                    else if (_s8 == 0x1e4) {
                      return 3.6;
                      break;
                    }
                    else if (_s8 == 0x1e8) {
                      return -13.5;
                      break;
                    }
                    else if (_s8 == 0x1ed) {
                      return -5.0;
                    }
                    else {
                      return NAN;
                    }
                  } while (0);
                }
                break;
              }
              if (key == 0x105) {
                return -5.2;
                break;
              }
              {
                const int _s7 = key;
                do {
                  if (_s7 == 2 || _s7 == 3 || _s7 == 7 || _s7 == 0xb || _s7 == 0x35 || _s7 == 0x59 || _s7 == 0x61 || _s7 == 0x65) {
                    return -10.0;
                    break;
                  }
                  else if (_s7 == 4) {
                    return -5.0;
                    break;
                  }
                  else if (_s7 == 6) {
                    return -4.8;
                    break;
                  }
                  else if (_s7 == 8) {
                    return -2.4;
                    break;
                  }
                  else if (_s7 == 9) {
                    return -4.3;
                    break;
                  }
                  else if (_s7 == 0xc) {
                    return -1.67;
                    break;
                  }
                  else if (_s7 == 0xe) {
                    return -4.74;
                    break;
                  }
                  else if (_s7 == 0x10) {
                    return -0.1;
                    break;
                  }
                  else if (_s7 == 0x11 || _s7 == 0x1d || _s7 == 0x1f || _s7 == 0x25 || _s7 == 0x49 || _s7 == 0x4f || _s7 == 0x53 || _s7 == 0x6d || _s7 == 0x7f || _s7 == 0x8b || _s7 == 0x95 || _s7 == 0x9d || _s7 == 0xa3) {
                    return -10.08;
                    break;
                  }
                  else if (_s7 == 0x12) {
                    return 2.7;
                    break;
                  }
                  else if (_s7 == 0x16) {
                    return -4.91;
                    break;
                  }
                  else if (_s7 == 0x18) {
                    return 1.77;
                    break;
                  }
                  else if (_s7 == 0x1c) {
                    return -1.54;
                    break;
                  }
                  else if (_s7 == 0x21) {
                    return -4.29;
                    break;
                  }
                  else if (_s7 == 0x22 || _s7 == 0x74 || _s7 == 0x7c || _s7 == 0xae || _s7 == 0xba) {
                    return -5.2;
                  }
                  else if (_s7 == 0x24) {
                    return 6.8;
                    break;
                  }
                  else if (_s7 == 0x26) {
                    return 22.5;
                    break;
                  }
                  else if (_s7 == 0x2c || _s7 == 0x42 || _s7 == 99) {
                    return -0.98;
                  }
                  else if (_s7 == 0x33) {
                    return -3.8;
                    break;
                  }
                  else if (_s7 == 0x38) {
                    return 1.32;
                    break;
                  }
                  else if (_s7 == 0x39) {
                    return 22.9;
                    break;
                  }
                  else if (_s7 == 0x3a || _s7 == 0x3e || _s7 == 0x57 || _s7 == 0x5d || _s7 == 0xcb || _s7 == 0xd9) {
                    return -6.6;
                  }
                  else if (_s7 == 0x44) {
                    return -1.7;
                  }
                  else if (_s7 == 0x4a) {
                    return -6.0;
                    break;
                  }
                  else if (_s7 == 0x4c) {
                    return 25.8;
                    break;
                  }
                  else if (_s7 == 0x52) {
                    return 19.1;
                    break;
                  }
                  else if (_s7 == 0x56) {
                    return -15.1;
                    break;
                  }
                  else if (_s7 == 0x58) {
                    return 2.92;
                    break;
                  }
                  else if (_s7 == 0x5e) {
                    return 19.4;
                    break;
                  }
                  else if (_s7 == 0x67 || _s7 == 0x6b) {
                    return -10.1;
                    break;
                  }
                  else if (_s7 == 0x6a) {
                    return -8.1;
                    break;
                  }
                  else if (_s7 == 0x76) {
                    return -53.2;
                    break;
                  }
                  else if (_s7 == 0x77 || _s7 == 0xbb) {
                    return -5.4;
                    break;
                  }
                  else if (_s7 == 0x79) {
                    return -10.66;
                    break;
                  }
                  else if (_s7 == 0x7a) {
                    return -16.7;
                    break;
                  }
                  else if (_s7 == 0x86) {
                    return -4.5;
                    break;
                  }
                  else if (_s7 == 0x88 || _s7 == 0xcc) {
                    return 1.4;
                    break;
                  }
                  else if (_s7 == 0x8e) {
                    return 8.0;
                    break;
                  }
                  else if (_s7 == 0x92) {
                    return -2.47;
                    break;
                  }
                  else if (_s7 == 0x94 || _s7 == 0xa6) {
                    return -3.4;
                    break;
                  }
                  else if (_s7 == 0x98) {
                    return 29.0;
                    break;
                  }
                  else if (_s7 == 0x9f) {
                    return -6.9;
                    break;
                  }
                  else if (_s7 == 0xa4) {
                    return 22.2;
                    break;
                  }
                  else if (_s7 == 0xac) {
                    return -15.8;
                    break;
                  }
                  else if (_s7 == 0xb1) {
                    return -51.9;
                    break;
                  }
                  else if (_s7 == 0xb2) {
                    return -5.64;
                    break;
                  }
                  else if (_s7 == 0xb7) {
                    return -15.0;
                    break;
                  }
                  else if (_s7 == 0xc2) {
                    return -7.72;
                    break;
                  }
                  else if (_s7 == 0xc9) {
                    return -3.0;
                    break;
                  }
                  else if (_s7 == 0xca) {
                    return -7.68;
                    break;
                  }
                  else if (_s7 == 0xce) {
                    return -2.22;
                    break;
                  }
                  else if (_s7 == 0xd4) {
                    return -7.2;
                    break;
                  }
                  else if (_s7 == 0xd5) {
                    return 8.1;
                    break;
                  }
                  else if (_s7 == 0xd6) {
                    return -2.2;
                    break;
                  }
                  else if (_s7 == 0xda) {
                    return -2.18;
                    break;
                  }
                  else if (_s7 == 0xe8 || _s7 == 0xf8) {
                    return -3.2;
                  }
                  else if (_s7 == 0xec) {
                    return -50.0;
                    break;
                  }
                  else if (_s7 == 0xf2) {
                    return -1.1;
                  }
                  else if (_s7 == 0xf4) {
                    return -14.6;
                    break;
                  }
                  else if (_s7 == 0xfe) {
                    return -1.8;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
              break;
            }
            else if (_s4 == 3) {
              key = prod;
              if (0x10b < key) {
                if (key < 0x4e0) {
                  if (key == 0x4df) {
                    return -0.5;
                  }
                  if (key < 0x248) {
                    if (key == 0x247) {
                      return 10.4;
                    }
                    else if (key < 0x16a) {
                      if (key == 0x169) {
                        return 34.1;
                      }
                      else if (key == 0x121) {
                        return 13.3;
                      }
                      else {
                        if (key == 0x123) {
                          return 4.9;
                        }
                        if (key == 0x13f) {
                          return 8.64;
                        }
                        if (key != 0x143) {
                          return NAN;
                        }
                        return 23.7;
                      }
                    }
                    else if (key == 0x173) {
                      return 7.6;
                    }
                    else {
                      if ((key == 0x1ed) || (key == 0x20f)) {
                        return 11.6;
                      }
                      if (key != 0x227) {
                        return NAN;
                      }
                      return 16.8;
                    }
                  }
                  else if (key < 0x3c2) {
                    if (key == 0x3c1) {
                      return 67.09;
                    }
                    else {
                      if (key != 0x275) {
                        if ((key == 0x349) || (key == 899)) {
                          return -0.5;
                        }
                        if (key != 0x385) {
                          return NAN;
                        }
                      }
                      return 11.6;
                    }
                  }
                  else {
                    if (key == 0x3da) {
                      return -5.2;
                    }
                    if (key == 0x40d) {
                      return 5.75;
                    }
                    else {
                      if (key == 0x431) {
                        return -0.5;
                      }
                      if (key != 0x47b) {
                        return NAN;
                      }
                      return -11.21;
                    }
                  }
                }
                else if (key < 0xafe) {
                  if (key == 0xafd) {
                    return 6.4;
                  }
                  else if (key < 0x73a) {
                    if (key == 0x739) {
                      return -20.05;
                    }
                    else {
                      if (key == 0x535) {
                        return -0.5;
                      }
                      if (key == 0x559) {
                        return 3.04;
                      }
                      else {
                        if (key != 0x637) {
                          if (key == 0x6e9) {
                            return -1.1;
                          }
                          return NAN;
                        }
                        return 2.16;
                      }
                    }
                  }
                  else {
                    if ((key != 0x763) && (key != 0x8d3)) {
                      if ((key == 0xa15) || (key == 0xac7)) {
                        return -1.15;
                      }
                      return NAN;
                    }
                    return -1.1;
                  }
                }
                else if (key < 0xe8a) {
                  if (key == 0xe89) {
                    return -1.7;
                  }
                  if (key == 0xb71) {
                    return 6.4;
                  }
                  if (key == 0xcdd) {
                    return -1.15;
                  }
                  else if (key == 0xd99) {
                    return -78.2;
                  }
                  else {
                    if (key != 0xe0f) {
                      return NAN;
                    }
                    return -43.2;
                  }
                }
                else {
                  if (key == 0xf71) {
                    return -31.3;
                    break;
                  }
                  if (key == 0xff7) {
                    return 6.5;
                  }
                  else {
                    if (key != 0x1481) {
                      return NAN;
                    }
                    return 68.27;
                  }
                }
              }
              if (key == 0x10b) {
                return 8.9;
              }
              else {
                {
                  const int _s8 = key;
                  do {
                    if (_s8 == 1) {
                      return 6.27;
                      break;
                    }
                    else if (_s8 == 2) {
                      return 8.55;
                      break;
                    }
                    else if (_s8 == 3 || _s8 == 0x1f) {
                      return 6.78;
                      break;
                    }
                    else if (_s8 == 4) {
                      return 10.19;
                      break;
                    }
                    else if (_s8 == 6 || _s8 == 0x3e) {
                      return 8.76;
                      break;
                    }
                    else if (_s8 == 7) {
                      return 6.74;
                      break;
                    }
                    else if (_s8 == 9 || _s8 == 0x57 || _s8 == 0x5d) {
                      return 4.6;
                      break;
                    }
                    else if (_s8 == 0xb) {
                      return 6.8;
                    }
                    else if (_s8 == 0xe) {
                      return 9.5;
                      break;
                    }
                    else if (_s8 == 0x11) {
                      return 5.0;
                      break;
                    }
                    else if (_s8 == 0x13) {
                      return 37.4;
                      break;
                    }
                    else if (_s8 == 0x16) {
                      return 8.64;
                      break;
                    }
                    else if (_s8 == 0x1d || _s8 == 0x3a || _s8 == 0x6f || _s8 == 0x81) {
                      return -0.5;
                    }
                    else if (_s8 == 0x21) {
                      return 13.0;
                    }
                    else if (_s8 == 0x22) {
                      return 7.5;
                      break;
                    }
                    else if (_s8 == 0x2b) {
                      return 0.0;
                      break;
                    }
                    else if (_s8 == 0x33) {
                      return 4.9;
                      break;
                    }
                    else if (_s8 == 0x35 || _s8 == 0x59) {
                      return 8.6;
                      break;
                    }
                    else if (_s8 == 0x39) {
                      return 19.35;
                      break;
                    }
                    else if (_s8 == 0x3b) {
                      return -35.1;
                      break;
                    }
                    else if (_s8 == 0x3d) {
                      return 0.6;
                      break;
                    }
                    else if (_s8 == 0x43) {
                      return 11.5;
                      break;
                    }
                    else if (_s8 == 0x47) {
                      return 24.8;
                      break;
                    }
                    else if (_s8 == 0x65) {
                      return 12.5;
                      break;
                    }
                    else if (_s8 == 0x67) {
                      return 15.6;
                    }
                    else if (_s8 == 0x6a) {
                      return 10.3;
                      break;
                    }
                    else if (_s8 == 0x6d) {
                      return 8.77;
                      break;
                    }
                    else if (_s8 == 0x76) {
                      return -32.5;
                      break;
                    }
                    else if (_s8 == 0x79 || _s8 == 0xbb) {
                      return 8.0;
                    }
                    else if (_s8 == 0x7a) {
                      return -1.3;
                    }
                    else if (_s8 == 0x9f) {
                      return 8.9;
                    }
                    else if (_s8 == 0xb2) {
                      return 10.92;
                      break;
                    }
                    else if (_s8 == 0xb7) {
                      return 1.45;
                      break;
                    }
                    else if (_s8 == 0xca) {
                      return 14.5;
                    }
                    else {
                      return NAN;
                    }
                  } while (0);
                }
              }
            }
            else if (_s4 == 5) {
              return 34.0;
              break;
            }
            else if (_s4 == 7) {
              {
                const int _s7 = prod;
                do {
                  if (_s7 == 1) {
                    return 27.1;
                    break;
                  }
                  else if (_s7 == 2) {
                    return 27.3;
                    break;
                  }
                  else if (_s7 == 3) {
                    return 27.9;
                    break;
                  }
                  else if (_s7 == 7) {
                    return 25.3;
                    break;
                  }
                  else if (_s7 == 0xb) {
                    return 24.6;
                    break;
                  }
                  else if (_s7 == 0x13) {
                    return 63.8;
                    break;
                  }
                  else if (_s7 == 0x3b) {
                    return -1.3;
                    break;
                  }
                  else if (_s7 == 0x3d) {
                    return 33.7;
                    break;
                  }
                  else if (_s7 == 0x43) {
                    return 31.9;
                    break;
                  }
                  else if (_s7 == 0x47) {
                    return 33.8;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
            }
            else if (_s4 == 0xb) {
              key = prod;
              if (0x13f < key) {
                if (key == 0x155) {
                  return -0.5;
                }
                if (key == 0x247) {
                  return -0.9;
                }
                return NAN;
              }
              if (key != 0x13f) {
                {
                  const int _s8 = key;
                  do {
                    if (_s8 == 1) {
                      return 3.31;
                      break;
                    }
                    else if (_s8 == 2) {
                      return 5.49;
                      break;
                    }
                    else if (_s8 == 3 || _s8 == 0x21) {
                      return 5.8;
                      break;
                    }
                    else if (_s8 == 7) {
                      return 5.68;
                      break;
                    }
                    else if (_s8 == 0xb) {
                      return 5.23;
                      break;
                    }
                    else if (_s8 == 0x11) {
                      return 3.7;
                      break;
                    }
                    else if (_s8 == 0x13) {
                      return 35.8;
                      break;
                    }
                    else if (_s8 == 0x1d || _s8 == 0x1f || _s8 == 0x25 || _s8 == 0x29) {
                      return -0.5;
                    }
                    else if (_s8 == 0x2b) {
                      return 0.0;
                    }
                    else if (_s8 == 0x35 || _s8 == 0x59) {
                      return -0.9;
                      break;
                    }
                    else if (_s8 == 0x3b) {
                      return -42.8;
                      break;
                    }
                    else if (_s8 == 0x3d) {
                      return -3.8;
                    }
                    else if (_s8 == 0x43) {
                      return 8.7;
                      break;
                    }
                    else if (_s8 == 0x47) {
                      return 22.5;
                    }
                    else if (_s8 == 0x49 || _s8 == 0x9d) {
                      return -1.8;
                    }
                    else if (_s8 == 0x4f || _s8 == 0x53 || _s8 == 0x61 || _s8 == 0x65) {
                      return 2.3;
                      break;
                    }
                    else if (_s8 == 0x6d) {
                      return 5.51;
                    }
                    else {
                      return NAN;
                    }
                  } while (0);
                }
              }
              return -0.5;
              break;
            }
            else if (_s4 == 0xd) {
              key = prod;
              if (key != 0x625) {
                if (key == 0x743) {
                  return 4.34;
                }
                else {
                  if (key != 0x895) {
                    return NAN;
                  }
                  return -0.54;
                }
              }
              return 5.53;
              break;
            }
            else if (_s4 == 0x11) {
              key = prod;
              if (0x10b < key) {
                if (key < 0x34a) {
                  if ((key == 0x349) || (key == 0x13f)) {
                    return -32.8;
                  }
                  if (key == 0x173) {
                    return -39.5;
                  }
                  else if (key == 0x247) {
                    return -36.6;
                  }
                  else {
                    if (key == 0x2e1) {
                      return -31.7;
                    }
                    if (key != 0x30d) {
                      return NAN;
                    }
                    return -17.6;
                  }
                }
                else {
                  if (key == 0x385) {
                    return -29.3;
                  }
                  if (key == 0x3d3) {
                    return -30.9;
                  }
                  if (key != 0xaf9) {
                    if (key == 0xca1) {
                      return -49.2;
                    }
                    return NAN;
                  }
                  return -29.9;
                }
              }
              if (key == 0x10b) {
                return -32.4;
              }
              else {
                {
                  const int _s8 = key;
                  do {
                    if (_s8 == 1) {
                      return -26.0;
                      break;
                    }
                    else if (_s8 == 2 || _s8 == 7 || _s8 == 0xb || _s8 == 0x22) {
                      return -29.1;
                      break;
                    }
                    else if (_s8 == 3) {
                      return -27.6;
                      break;
                    }
                    else if (_s8 == 4) {
                      return -31.7;
                      break;
                    }
                    else if (_s8 == 6) {
                      return -32.4;
                    }
                    else if (_s8 == 9 || _s8 == 0xe) {
                      return -30.0;
                      break;
                    }
                    else if (_s8 == 0x11) {
                      return -25.3;
                      break;
                    }
                    else if (_s8 == 0x16) {
                      return -30.9;
                      break;
                    }
                    else if (_s8 == 0x1d) {
                      return -29.6;
                      break;
                    }
                    else if (_s8 == 0x21) {
                      return -39.8;
                      break;
                    }
                    else if (_s8 == 0x33) {
                      return -28.3;
                      break;
                    }
                    else if (_s8 == 0x35) {
                      return -32.1;
                      break;
                    }
                    else if (_s8 == 0x3a || _s8 == 0x57) {
                      return -32.8;
                      break;
                    }
                    else if (_s8 == 0x6a) {
                      return -35.2;
                      break;
                    }
                    else if (_s8 == 0x76) {
                      return -95.5;
                      break;
                    }
                    else if (_s8 == 0x79) {
                      return -25.8;
                      break;
                    }
                    else if (_s8 == 0x8e) {
                      return -20.1;
                      break;
                    }
                    else if (_s8 == 0x9f) {
                      return -28.7;
                      break;
                    }
                    else if (_s8 == 0xb2) {
                      return -31.56;
                    }
                    else if (_s8 == 0xbb) {
                      return -26.8;
                    }
                    else {
                      return NAN;
                    }
                  } while (0);
                }
              }
            }
            else if (_s4 == 0x13 || _s4 == 0x17) {
              break;
            }
            else {
              return NAN;
            }
          } while (0);
        }
        break;
      }
      else if (_s1 == 7) {
        {
          const int _s4 = code;
          do {
            if (_s4 == 0x1d) {
              key = prod;
              if (0x102 < key) {
                if (key < 0x20d) {
                  if (key == 0x20c) {
                    return 39.1;
                  }
                  else {
                    {
                      const int _s10 = key;
                      do {
                        if (_s10 == 0x105) {
                          return 29.2;
                        }
                        else if (_s10 == 0x117 || _s10 == 0x14d) {
                          return 30.0;
                        }
                        else if (_s10 == 0x121) {
                          return -18.5;
                          break;
                        }
                        else if (_s10 == 0x124) {
                          return 32.2;
                          break;
                        }
                        else if (_s10 == 0x12f) {
                          return -4.4;
                        }
                        else if (_s10 == 0x13f) {
                          return 22.1;
                          break;
                        }
                        else if (_s10 == 0x14c || _s10 == 0x183) {
                          return 17.8;
                        }
                        else if (_s10 == 0x164) {
                          return 29.9;
                          break;
                        }
                        else if (_s10 == 0x176 || _s10 == 0x1fa) {
                          return 6.0;
                        }
                        else if (_s10 == 0x184) {
                          return 16.0;
                          break;
                        }
                        else if (_s10 == 0x194) {
                          return -20.4;
                          break;
                        }
                        else if (_s10 == 0x19c) {
                          return -9.9;
                        }
                        else {
                          return NAN;
                        }
                      } while (0);
                    }
                  }
                }
                else if (key < 0xa8a) {
                  if (key == 0xa89) {
                    return 30.0;
                  }
                  else if (key < 0x47c) {
                    if (key != 0x47b) {
                      if (key < 0x2ab) {
                        if (key != 0x2aa) {
                          if (key == 0x213) {
                            return -7.8;
                          }
                          if (key == 0x231) {
                            return 6.0;
                          }
                          if (key == 0x242) {
                            return -5.9;
                          }
                          if (key != 0x27e) {
                            return NAN;
                          }
                        }
                      }
                      else if ((key != 0x32e) && (key != 0x3ff)) {
                        if ((key == 0x42b) || (key == 0x457)) {
                          return 0.4;
                        }
                        return NAN;
                      }
                      return 30.0;
                    }
                    return 50.88;
                  }
                  else if (key < 0x6b6) {
                    if (key == 0x6b5) {
                      return -18.5;
                    }
                    if (key == 0x4c5) {
                      return 30.0;
                    }
                    if (key == 0x4df) {
                      return 19.29;
                    }
                    else if (key == 0x601) {
                      return 12.2;
                    }
                    else {
                      if (key != 0x66b) {
                        return NAN;
                      }
                      return 26.13;
                    }
                  }
                  else if (key == 0x7a9) {
                    return 29.44;
                  }
                  else {
                    if (key == 0x809) {
                      return 6.0;
                    }
                    if (key != 0x9be) {
                      return NAN;
                    }
                    return 32.91;
                  }
                }
                else if (key < 0x13d3) {
                  if (key == 0x13d2) {
                    return -0.1;
                  }
                  if (key < 0xea8) {
                    if (key == 0xea7) {
                      return 30.0;
                    }
                    if (key == 0xc6b) {
                      return -0.5;
                    }
                    if (key == 0xc93) {
                      return 29.64;
                    }
                    else if (key == 0xdb5) {
                      return 36.3;
                    }
                    else {
                      if (key != 0xe9d) {
                        return NAN;
                      }
                      return 26.35;
                    }
                  }
                  else if (key == 3999) {
                    return 45.11;
                  }
                  else {
                    if (key == 0x117d) {
                      return 30.0;
                    }
                    if (key != 0x12a5) {
                      return NAN;
                    }
                    return 44.05;
                  }
                }
                else if (key < 0xb43c) {
                  if (key == 0xb43b) {
                    return 41.31;
                  }
                  else if (key == 0x15ab) {
                    return 14.79;
                  }
                  else {
                    if (key == 0x1b32) {
                      return -7.8;
                    }
                    if (key == 0x9701) {
                      return 52.36;
                    }
                    else {
                      if (key != 0xa16b) {
                        return NAN;
                      }
                      return 66.5;
                    }
                  }
                }
                else if (key == 0xc0a9) {
                  return 52.25;
                }
                else if (key == 0xe5f3) {
                  return 47.56;
                }
                else {
                  if (key != 0x18a55) {
                    return NAN;
                  }
                  return 5.94;
                }
                break;
              }
              if (key == 0x102) {
                return -4.06;
                break;
              }
              {
                const int _s7 = key;
                do {
                  if (_s7 == 1) {
                    if (type_code == 4) {
                      return 0.0;
                    }
                    return NAN;
                  }
                  else if (_s7 == 2 || _s7 == 3 || _s7 == 0xb || _s7 == 0x35) {
                    return 4.8;
                    break;
                  }
                  else if (_s7 == 4 || _s7 == 6 || _s7 == 9) {
                    return 15.4;
                    break;
                  }
                  else if (_s7 == 8 || _s7 == 0xc || _s7 == 0x12 || _s7 == 0x1b) {
                    return 24.4;
                  }
                  else if (_s7 == 0x11) {
                    return -14.9;
                  }
                  else if (_s7 == 0x16 || _s7 == 0x21) {
                    return 14.9;
                    break;
                  }
                  else if (_s7 == 0x17) {
                    return 12.78;
                    break;
                  }
                  else if (_s7 == 0x1d) {
                    return 11.4;
                    break;
                  }
                  else if (_s7 == 0x22 || _s7 == 0x33 || _s7 == 0x45) {
                    return -4.4;
                    break;
                  }
                  else if (_s7 == 0x2c || _s7 == 0x42 || _s7 == 99) {
                    return 26.2;
                    break;
                  }
                  else if (_s7 == 0x3a) {
                    return 20.9;
                    break;
                  }
                  else if (_s7 == 0x3e || _s7 == 0x5d) {
                    return 21.0;
                    break;
                  }
                  else if (_s7 == 0x44 || _s7 == 0x5c || _s7 == 0x66 || _s7 == 0x8a || _s7 == 0x99) {
                    return 6.0;
                    break;
                  }
                  else if (_s7 == 0x57 || _s7 == 0x6f) {
                    return 21.5;
                    break;
                  }
                  else if (_s7 == 0x74 || _s7 == 0x7c || _s7 == 0x94) {
                    return 29.2;
                    break;
                  }
                  else if (_s7 == 0x79) {
                    return 16.3;
                    break;
                  }
                  else if (_s7 == 0x81) {
                    return 3.32;
                    break;
                  }
                  else if (_s7 == 0xa4 || _s7 == 0xac) {
                    return 17.8;
                    break;
                  }
                  else if (_s7 == 0xae || _s7 == 0xba || _s7 == 0xde) {
                    return 30.0;
                  }
                  else if (_s7 == 0xbb) {
                    return 0.4;
                    break;
                  }
                  else if (_s7 == 0xf2) {
                    return 28.8;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
              break;
            }
            else if (_s4 == 0x1f) {
              key = prod;
              if (key < 0x602) {
                if (key == 0x601) {
                  return 4.09;
                }
                else {
                  {
                    const int _s9 = key;
                    do {
                      if (_s9 == 1) {
                        return 16.3;
                      }
                      else if (_s9 == 2) {
                        return 21.3;
                        break;
                      }
                      else if (_s9 == 3 || _s9 == 0xb || _s9 == 0x13 || _s9 == 0x1d) {
                        return 16.7;
                        break;
                      }
                      else if (_s9 == 6) {
                        return 47.77;
                        break;
                      }
                      else if (_s9 == 0x1f || _s9 == 0x25) {
                        return 21.6;
                        break;
                      }
                      else if (_s9 == 0x35) {
                        return 26.24;
                        break;
                      }
                      else if (_s9 == 0x4a) {
                        return 23.25;
                        break;
                      }
                      else if (_s9 == 0x57) {
                        return 39.34;
                      }
                      else {
                        return NAN;
                      }
                    } while (0);
                  }
                }
              }
              else if (key == 0x66b) {
                return 43.7;
              }
              else {
                if (key != 0xaf9) {
                  return NAN;
                }
                return 4.42;
              }
              break;
            }
            else if (_s4 == 0x25) {
              {
                const int _s7 = prod;
                do {
                  if (_s7 == 1) {
                    return 25.1;
                    break;
                  }
                  else if (_s7 == 2 || _s7 == 3 || _s7 == 0xb) {
                    return 27.0;
                    break;
                  }
                  else if (_s7 == 0x1d || _s7 == 0x1f) {
                    return 23.0;
                    break;
                  }
                  else if (_s7 == 0x25) {
                    return 20.03;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
              break;
            }
            else if (_s4 == 0x29 || _s4 == 0x2b || _s4 == 0x2f || _s4 == 0xb5) {
              return 0.0;
            }
            else {
              return NAN;
            }
          } while (0);
        }
      }
      else if (_s1 == 8) {
        if (code == 0x35) {
          key = prod;
          if (0x106 < key) {
            if (key < 0x3c2) {
              if (key == 0x3c1) {
                return -7.97;
              }
              else if (key == 0x121) {
                return -46.2;
              }
              else {
                if (key == 0x323) {
                  return -23.5;
                }
                if (key != 0x385) {
                  return NAN;
                }
                return -19.0;
              }
            }
            else {
              if (key == 0x457) {
                return -36.7;
              }
              if (key == 0xaf9) {
                return 19.0;
              }
              else {
                if (key != 0x1ae9) {
                  return NAN;
                }
                return -54.5;
              }
            }
          }
          if (key == 0x106) {
            return -23.5;
          }
          else {
            {
              const int _s6 = key;
              do {
                if (_s6 == 1) {
                  return -57.8;
                  break;
                }
                else if (_s6 == 2) {
                  return -37.85;
                  break;
                }
                else if (_s6 == 3) {
                  return -44.6;
                  break;
                }
                else if (_s6 == 4 || _s6 == 0x92 || _s6 == 0xdb || _s6 == 0xe2) {
                  return -23.5;
                }
                else if (_s6 == 6) {
                  return -30.5;
                  break;
                }
                else if (_s6 == 9) {
                  return -33.0;
                  break;
                }
                else if (_s6 == 0xb) {
                  return -37.9;
                  break;
                }
                else if (_s6 == 0x11) {
                  return -58.0;
                  break;
                }
                else if (_s6 == 0x16) {
                  return -21.7;
                  break;
                }
                else if (_s6 == 0x1d || _s6 == 0x1f) {
                  return 10.94;
                  break;
                }
                else if (_s6 == 0x21) {
                  return -25.0;
                  break;
                }
                else if (_s6 == 0x22) {
                  return -43.1;
                  break;
                }
                else if (_s6 == 0x26) {
                  return 2.0;
                  break;
                }
                else if (_s6 == 0x33) {
                  return -44.8;
                  break;
                }
                else if (_s6 == 0x35) {
                  return -16.27;
                  break;
                }
                else if (_s6 == 0x39) {
                  return 7.5;
                }
                else if (_s6 == 0x49) {
                  return -58.7;
                  break;
                }
                else if (_s6 == 0x52) {
                  return -5.9;
                  break;
                }
                else if (_s6 == 0x53) {
                  return -65.0;
                  break;
                }
                else if (_s6 == 0x56) {
                  return -19.4;
                  break;
                }
                else if (_s6 == 0x65) {
                  return -38.0;
                  break;
                }
                else if (_s6 == 0x67) {
                  return -115.5;
                  break;
                }
                else if (_s6 == 0x6a) {
                  return -4.5;
                }
                else if (_s6 == 0x79) {
                  return -18.9;
                  break;
                }
                else if (_s6 == 0x9e || _s6 == 0xa6) {
                  return -40.7;
                  break;
                }
                else if (_s6 == 0xbb) {
                  return -36.7;
                }
                else if (_s6 == 0xce) {
                  return -69.4;
                  break;
                }
                else if (_s6 == 0xd1) {
                  return 7.0;
                }
                else {
                  return NAN;
                }
              } while (0);
            }
          }
        }
        break;
      }
      else if (_s1 == 9 || _s1 == 0x11 || _s1 == 0x23 || _s1 == 0x35) {
        break;
      }
      else if (_s1 == 0xd) {
        if (prod != 8) {
          return NAN;
        }
        return 9.2;
        break;
      }
      else if (_s1 == 0xf) {
        key = code;
        if (key == 0x49) {
          key = prod;
          if (key == 8) {
            return 7.0;
            break;
          }
          if (key == 0x533) {
            return 28.3;
          }
          else if (key == 0x1d12) {
            return -50.1;
          }
          else {
            if ((key != 0x5f45) && (key != 0x2458d)) {
              return NAN;
            }
            return -66.8;
          }
        }
        else if (key == 0x4f) {
          key = prod;
          if (key < 0x6dafa) {
            if (key == 0x6daf9) {
              return -22.9;
            }
            else if (key == 0x10) {
              return 0.5;
            }
            else {
              if (key == 0xa66) {
                return 28.3;
              }
              if (key != 0x3a04) {
                return NAN;
              }
              return -15.5;
            }
          }
          else if (key == 0x9f2579) {
            return -43.4;
          }
          else {
            if (key != 0xd2d109) {
              return NAN;
            }
            return -58.2;
          }
        }
        else {
          if (key != 0x53) {
            return NAN;
          }
          key = prod;
          if (key < 0x1d13) {
            if (key == 0x1d12) {
              return -123.0;
            }
            else if (key == 8) {
              return -72.8;
            }
            else if (key == 0x533) {
              return -52.9;
            }
            else if (key == 0x15f2) {
              return -99.5;
            }
            else {
              if (key != 0x1942) {
                return NAN;
              }
              return -112.6;
            }
          }
          else if ((key == 0x5f45) || (key == 0x2458d)) {
            return -104.6;
          }
          else {
            if (key != 0x28763) {
              return NAN;
            }
            return -167.7;
          }
        }
      }
      else if (_s1 == 0x10) {
        key = code;
        if (key == 0x59) {
          key = prod;
          if (key < 0x3d4) {
            if (key == 0x3d3) {
              return 13.52;
            }
            else {
              {
                const int _s7 = key;
                do {
                  if (_s7 == 2) {
                    return 4.68;
                    break;
                  }
                  else if (_s7 == 3) {
                    return 6.1;
                    break;
                  }
                  else if (_s7 == 4) {
                    return 11.34;
                    break;
                  }
                  else if (_s7 == 6) {
                    return 11.99;
                    break;
                  }
                  else if (_s7 == 9) {
                    return 13.47;
                    break;
                  }
                  else if (_s7 == 0xb) {
                    return 11.01;
                    break;
                  }
                  else if (_s7 == 0x11) {
                    return -1.41;
                    break;
                  }
                  else if (_s7 == 0x16) {
                    return 19.16;
                    break;
                  }
                  else if (_s7 == 0x22) {
                    return -43.1;
                  }
                  else if (_s7 == 0x59) {
                    return 1.9;
                    break;
                  }
                  else if (_s7 == 0x79) {
                    return 25.9;
                    break;
                  }
                  else if (_s7 == 0xb2) {
                    return 6.72;
                    break;
                  }
                  else if (_s7 == 0xce) {
                    return -14.5;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
            }
          }
          else {
            if (key == 0x46d) {
              return -7.8;
            }
            if (key == 0xa15) {
              return -4.9;
            }
            else {
              if (key != 0x1ef1) {
                return NAN;
              }
              return 3.2;
            }
          }
        }
        else if (key == 0x61) {
          key = prod;
          if ((key == 4) || (key == 6)) {
            return -14.41;
          }
          else if (key == 0x79) {
            return -12.0;
          }
          else {
            if (key == 0x349) {
              return -31.56;
            }
            if (key != 0xaf9) {
              return NAN;
            }
            return -51.0;
          }
        }
        else {
          if (key != 0x65) {
            return NAN;
          }
          key = prod;
          if (0x57 < key) {
            if (key < 0x458) {
              if (key == 0x457) {
                return -76.25;
              }
              else {
                if (key != 0x79) {
                  if ((key == 0x13f) || (key == 0x349)) {
                    return -31.56;
                  }
                  return NAN;
                }
                return -68.58;
              }
            }
            else if (key == 0x601) {
              return -66.28;
            }
            else {
              if (key != 0xaf9) {
                return NAN;
              }
              return -101.0;
            }
          }
          if (key == 0x57) {
            return -31.56;
          }
          else {
            {
              const int _s6 = key;
              do {
                if (_s6 == 4) {
                  return -69.74;
                  break;
                }
                else if (_s6 == 6) {
                  return -71.67;
                  break;
                }
                else if (_s6 == 9) {
                  return -73.6;
                  break;
                }
                else if (_s6 == 0x16) {
                  return -72.29;
                  break;
                }
                else if (_s6 == 0x21) {
                  return -68.6;
                  break;
                }
                else if (_s6 == 0x3a) {
                  return -31.56;
                }
                else {
                  return NAN;
                }
              } while (0);
            }
          }
        }
      }
      else if (_s1 == 0x16) {
        key = prod;
        if (key != 0xacad1) {
          if (key == 0x786631) {
            return -157.0;
          }
          return NAN;
        }
        return -123.0;
        break;
      }
      else if (_s1 == 0x18) {
        if (prod != 0x786631) {
          return NAN;
        }
        return -64.0;
        break;
      }
      else if (_s1 == 0x1e || _s1 == 0x50) {
        if (prod != 4) {
          return NAN;
        }
        return 33.3;
        break;
      }
      else if (_s1 == 0x20) {
        if (prod == 0x10) {
          return 36.2;
        }
        if (prod == 0x4b8) {
          return 15.6;
        }
        return NAN;
        break;
      }
      else if (_s1 == 0x30) {
        if (prod != 4) {
          return NAN;
        }
        return 46.4;
        break;
      }
      else if (_s1 == 0x32) {
        if (prod < 0x239) {
          if (prod == 0x238) {
            return 9.9;
          }
          if (prod < 0x52) {
            if (prod == 0x51) {
              return 36.2;
              break;
            }
            if (prod == 8) {
              return 34.8;
            }
            else {
              if (prod == 0x10) {
                return 36.2;
              }
              if (prod != 0x18) {
                return NAN;
              }
              return 37.6;
            }
          }
          else if (prod == 0x58) {
            return 34.9;
          }
          else {
            if (prod != 0x1e8) {
              if (prod == 0x218) {
                return -1.8;
              }
              return NAN;
            }
            return -9.8;
          }
        }
        else if (prod < 0x3a25) {
          if (prod == 0x3a24) {
            return -49.2;
          }
          else if (prod == 0x368) {
            return 26.4;
          }
          else {
            if (prod != 0x66f) {
              if (prod == 0x3931) {
                return 26.2;
              }
              return NAN;
            }
            return -8.2;
          }
        }
        else {
          if (prod == 0x82d1) {
            return -50.7;
            break;
          }
          if (prod == 0x6ed4a) {
            return -89.5;
          }
          else {
            if (prod != 0xa63ef) {
              return NAN;
            }
            return -82.2;
          }
        }
      }
      else if (_s1 == 0x52) {
        if (prod < 0x8f) {
          if (prod == 0x8e) {
            return 15.8;
          }
          else if (prod == 4) {
            return 42.5;
          }
          else if (prod == 0x79) {
            return 64.4;
          }
          else {
            if (prod != 0x7a) {
              if (prod == 0x86) {
                return 4.9;
              }
              return NAN;
            }
            return -2.8;
          }
        }
        else {
          if (prod == 0x29f) {
            return 9.9;
          }
          if (prod != 0x2e1) {
            if (prod == 0x30d) {
              return 27.9;
            }
            return NAN;
          }
          return 18.1;
        }
      }
      else {
        return NAN;
      }
    } while (0);
  }
  return 0.0;
}

static double ring_tail_a(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit);

static double ring_tail_b(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit);

static double ring_tail_c(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit);

static double ring_tail_d(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit);

static double ring_tail_e(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit);



// 여러 갈래가 함께 끝나는 곳
static double ring_tail_a(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit) {
  (void)sz; (void)n_C; (void)n_CO; (void)n_N; (void)n_O; (void)n_S; (void)n_SO2; (void)n_arCC; (void)n_sing; (void)n_sing2d; (void)n_dblCC; (void)n_other; (void)hit;
  if ((hit) && (n_arCC == 0)) {
    return ring_tail_b(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
  }
  return 0.0;
}

// 여러 갈래가 함께 끝나는 곳
static double ring_tail_b(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit) {
  (void)sz; (void)n_C; (void)n_CO; (void)n_N; (void)n_O; (void)n_S; (void)n_SO2; (void)n_arCC; (void)n_sing; (void)n_sing2d; (void)n_dblCC; (void)n_other; (void)hit;
  if (n_other == 0) {
    return 6.0;
  }
  return 0.0;
}

// 여러 갈래가 함께 끝나는 곳
static double ring_tail_c(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit) {
  (void)sz; (void)n_C; (void)n_CO; (void)n_N; (void)n_O; (void)n_S; (void)n_SO2; (void)n_arCC; (void)n_sing; (void)n_sing2d; (void)n_dblCC; (void)n_other; (void)hit;
  if (n_sing == 5) {
    if ((n_dblCC == 0) && (n_arCC == 0)) {
      return 4.5;
    }
  }
  else if ((n_sing == 4) && (n_dblCC == 1)) {
    return ring_tail_d(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
  }
  return 0.0;
}

// 여러 갈래가 함께 끝나는 곳
static double ring_tail_d(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit) {
  (void)sz; (void)n_C; (void)n_CO; (void)n_N; (void)n_O; (void)n_S; (void)n_SO2; (void)n_arCC; (void)n_sing; (void)n_sing2d; (void)n_dblCC; (void)n_other; (void)hit;
  if (n_arCC == 0) {
    return 3.6;
  }
  return 0.0;
}

// 여러 갈래가 함께 끝나는 곳
static double ring_tail_e(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other, bool hit) {
  (void)sz; (void)n_C; (void)n_CO; (void)n_N; (void)n_O; (void)n_S; (void)n_SO2; (void)n_arCC; (void)n_sing; (void)n_sing2d; (void)n_dblCC; (void)n_other; (void)hit;
  return 0.5;
}

// 고리 하나의 보정. 해당 없으면 0.0.
double ring_delta(int sz, int n_C, int n_CO, int n_N, int n_O, int n_S, int n_SO2, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other) {
  bool hit = false;
  {
    const int _s1 = sz;
    do {
      if (_s1 == 3) {
        if (n_C == 3) {
          if (n_sing == 3) {
            if (n_dblCC == 0) {
              return 27.7;
            }
          }
          else if (((n_sing == 2) && (n_dblCC + n_arCC == 1)) && (n_other == 0)) {
            return 53.7;
          }
        }
        else if ((n_C == 2) && (n_sing == 3)) {
          if ((n_N == 1) || (n_O == 1)) {
            return 27.7;
          }
          if (n_S == 1) {
            return 17.3;
          }
        }
        break;
      }
      else if (_s1 == 4) {
        if (n_C == 4) {
          if (n_sing == 4) {
            if (n_dblCC == 0) {
              return 26.8;
            }
          }
          else if ((n_sing == 3) && (n_dblCC == 1)) {
            return 29.8;
          }
        }
        else if (n_C == 3) {
          if (n_sing == 4) {
            if (n_CO == 1) {
              return 22.6;
            }
            else if (n_N == 1) {
              return 26.2;
            }
            else if (n_O == 1) {
              return 25.7;
            }
            else {
              if (n_S != 1) {
                break;
              }
              return 19.4;
            }
          }
        }
        else if ((((n_C == 2) && (n_CO == 1)) && (n_O == 1)) && (n_sing == 4)) {
          return 23.9;
        }
        break;
      }
      else if (_s1 == 5) {
        if (n_C == 5) {
          if (n_sing == 5) {
            if (n_dblCC + n_arCC == 0) {
              return 7.1;
            }
          }
          else if (n_sing == 4) {
            if (((n_dblCC == 1) && (n_arCC == 0)) && (n_other == 0)) {
              return 5.9;
            }
          }
          else if (n_sing == 3) {
            hit = n_dblCC == 2;
            if ((hit) && (n_arCC == 0)) {
              return ring_tail_b(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
            }
          }
        }
        else if (n_C == 4) {
          if (n_sing == 5) {
            if (n_CO == 1) {
              return 5.2;
            }
            else {
              if (n_N == 1) {
                return 6.8;
              }
              if (n_O == 1) {
                return 5.9;
              }
              if (n_S != 1) {
                break;
              }
              return 1.7;
            }
          }
          if (n_sing == 4) {
            if (((n_dblCC == 1) && (n_arCC == 0)) && (n_other == 0)) {
              if (n_O == 1) {
                return 4.7;
              }
              if (n_S == 1) {
                return 5.0;
              }
              if (n_SO2 == 1) {
                return 5.7;
              }
            }
          }
          else if (n_sing == 3) {
            if (((n_dblCC == 2) && (n_arCC == 0)) && ((n_other == 0 && (n_O == 1)))) {
              return -5.8;
            }
          }
          else if (((n_sing == 2) && (n_dblCC == 0)) && ((n_arCC == 3 && ((n_other == 0 && (n_S == 1)))))) {
            return -16.5;
          }
        }
        else if (n_C == 3) {
          if (n_O == 2) {
            if (n_sing == 5) {
              hit = n_dblCC == 0;
              return ring_tail_a(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
            }
            if ((((n_sing == 4) && (n_dblCC == 0)) && (n_arCC == 1)) && (n_other == 0)) {
              return 16.6;
            }
          }
        }
        else if ((n_C == 2) && (n_CO == 2)) {
          if ((n_O == 1) && (n_other == 0)) {
            if (n_sing == 5) {
              if ((n_dblCC == 0) && (n_arCC == 0)) {
                return 4.5;
              }
            }
            else if ((n_sing == 4) && (n_dblCC == 1)) {
              return ring_tail_d(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
            }
          }
          else if ((((n_N == 1) && (n_sing == 5)) && (n_dblCC == 0)) && ((n_arCC == 0 && (n_other == 0)))) {
            return 8.5;
          }
        }
        break;
      }
      else if (_s1 == 6) {
        if (n_C == 6) {
          if (n_sing == 6) {
            if (n_dblCC + n_arCC == 0) {
              return 0.7;
            }
          }
          else if (n_sing == 5) {
            if (((n_dblCC == 1) && (n_arCC == 0)) && (n_other == 0)) {
              return 1.4;
            }
          }
          else if ((((n_sing == 4) && (n_dblCC == 2)) && (n_arCC == 0)) && (n_other == 0)) {
            if (n_sing2d == 1) {
              return 4.8;
            }
            else {
              return 0.5;
            }
          }
        }
        else {
          if (n_C == 5) {
            if (n_sing == 6) {
              if (n_CO == 1) {
                return 2.2;
              }
              else if (n_N == 1) {
                return 1.0;
              }
              else {
                if (n_O == 1) {
                  return ring_tail_e(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
                }
                if (n_S != 1) {
                  break;
                }
                return 0.0;
              }
            }
            else {
              if (((n_sing != 5) || (n_dblCC != 1)) || ((n_arCC != 0 || ((n_other != 0 || (n_O != 1)))))) {
                break;
              }
              return 1.2;
            }
          }
          if (n_C == 4) {
            if ((((n_N == 2) && (n_sing == 6)) && (n_dblCC == 0)) && ((n_arCC == 0 && (n_other == 0)))) {
              return 1.1;
            }
            if (n_O == 2) {
              if (n_sing == 6) {
                if (((n_dblCC == 0) && (n_arCC == 0)) && (n_other == 0)) {
                  return 0.2;
                }
              }
              else if ((((n_sing == 5) && (n_dblCC == 0)) && (n_arCC == 1)) && (n_other == 0)) {
                return 2.0;
              }
            }
            else if (((n_O == 1) && (n_sing == 4)) && ((n_dblCC == 0 && ((n_arCC == 2 && (n_other == 0)))))) {
              return 2.3;
            }
          }
          else {
            if (n_C == 3) {
              if ((((n_O == 3) && (n_sing == 6)) && (n_dblCC == 0)) && ((n_arCC == 0 && (n_other == 0)))) {
                return 6.6;
              }
              else {
                if (((n_CO != 2) || (n_O != 1)) || ((n_sing != 6 || (((n_dblCC != 0 || (n_arCC != 0)) || (n_other != 0)))))) {
                  break;
                }
                return 0.8;
              }
            }
            if (((n_C == 2) && (n_CO == 2)) && ((n_O == 1 && (n_other == 0)))) {
              return ring_tail_c(sz, n_C, n_CO, n_N, n_O, n_S, n_SO2, n_arCC, n_sing, n_sing2d, n_dblCC, n_other, hit);
            }
          }
        }
        break;
      }
      else if (_s1 == 7) {
        if (n_C == 7) {
          if (n_sing == 7) {
            if (n_dblCC + n_arCC == 0) {
              return 6.8;
            }
          }
          else if (n_sing == 6) {
            if (((n_dblCC == 1) && (n_arCC == 0)) && (n_other == 0)) {
              return 5.4;
            }
          }
          else if (n_sing == 5) {
            if (((n_dblCC == 2) && (n_arCC == 0)) && ((n_other == 0 && (n_sing2d == 1)))) {
              return 6.6;
            }
          }
          else if ((((n_sing == 4) && (n_dblCC == 3)) && (n_arCC == 0)) && ((n_other == 0 && (n_sing2d == 2)))) {
            return 4.7;
          }
        }
        else if ((n_C == 6) && (n_sing == 7)) {
          if (n_CO == 1) {
            return 2.3;
          }
          else {
            if (n_S != 1) {
              break;
            }
            return 3.9;
          }
        }
        break;
      }
      else if (_s1 == 8) {
        if (n_C == 8) {
          if (n_sing == 8) {
            if (n_dblCC + n_arCC == 0) {
              return 10.3;
            }
          }
          else if (n_sing == 6) {
            if (((n_dblCC == 2) && (n_arCC == 0)) && (n_other == 0)) {
              n_other = n_sing2d + -1;
              if (n_other == 0) {
                return 6.0;
              }
            }
          }
          else if (n_sing == 5) {
            if (((n_dblCC == 3) && (n_arCC == 0)) && ((n_other == 0 && (n_sing2d == 2)))) {
              return 8.9;
            }
          }
          else if (((n_sing == 4) && (n_dblCC == 4)) && ((n_arCC == 0 && ((n_other == 0 && (n_sing2d == 4)))))) {
            return 17.1;
          }
        }
        else if (((n_C == 7) && (n_sing == 8)) && (n_CO == 1)) {
          return 1.5;
        }
        break;
      }
      else if (_s1 == 9) {
        if (n_C == 9) {
          if (n_sing == 9) {
            if (n_dblCC + n_arCC == 0) {
              return 13.3;
            }
          }
          else if ((((n_sing == 7) && (n_dblCC == 2)) && (n_arCC == 0)) && ((n_other == 0 && (n_sing2d == 1)))) {
            return 9.9;
          }
        }
        else if (((n_C == 8) && (n_sing == 9)) && (n_CO == 1)) {
          return 4.7;
        }
        break;
      }
      else if (_s1 == 10) {
        if (n_C == 10) {
          if ((n_sing == 10) && (n_dblCC + n_arCC == 0)) {
            return 13.1;
          }
        }
        else if ((n_C == 9) && (n_sing == 10)) {
          n_arCC = n_CO + -1;
          if (n_arCC == 0) {
            return 3.6;
          }
        }
        break;
      }
      else if (_s1 == 0xb) {
        if (n_C == 0xb) {
          if ((n_sing == 0xb) && (n_dblCC + n_arCC == 0)) {
            return 12.1;
          }
        }
        else if (((n_C == 10) && (n_sing == 0xb)) && (n_CO == 1)) {
          return 4.4;
        }
        break;
      }
      else if (_s1 == 0xc) {
        if (n_C == 0xc) {
          if ((n_sing == 0xc) && (n_dblCC + n_arCC == 0)) {
            return 5.0;
          }
        }
        else if ((n_C == 0xb) && ((n_sing == 0xc && (n_CO == 1)))) {
          return 3.0;
        }
        break;
      }
      else if (_s1 == 0xd) {
        if (((n_C == 0xd) && (n_sing == 0xd)) && (n_dblCC + n_arCC == 0)) {
          return 6.1;
        }
      }
    } while (0);
  }
  return 0.0;
}

}  // namespace benson_table
}  // namespace gsi

