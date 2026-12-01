// Salmon 표가 Benson 쪽으로 새는 값.
//
// Salmon 표의 그룹 가운데 30곳은 2014 출력에서 `HOF_Salmon` 이 아니라
// **Benson 쪽 합** 에 더해진다. `HOF_Benson` 은 그보다 먼저 찍혀 영향이
// 없지만, `Detonation_*` 는 이 값이 더해진 Benson 합을 쓴다. 이 표는 그
// 기여만 담는다 — 구조는 `salmon_table.cpp` 와 같고 값만 다르다.
//
// 원자 하나는 원자 번호 `z` → 타입 코드 `code` → 이웃 코드의 곱 `prod`
// 순으로 갈라 내려가 값 하나에 닿는다. `key` 는 지금 갈라 보는 값이고,
// `hit` 은 여러 갈래가 함께 끝나는 곳(`*_tail_*`) 으로 넘기는 조건이다.
// 값은 2014 출력과 끝자리까지 맞으므로 고친 뒤에는 `verify.py` 로 확인한다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "salmon_stray_table.h"

#include <cmath>

namespace gsi {
namespace salmon_stray_table {

static double atom_tail_a(int z, int code, int prod, int type_code, int salmon_aux, int key, bool hit);



// 여러 갈래가 함께 끝나는 곳
static double atom_tail_a(int z, int code, int prod, int type_code, int salmon_aux, int key, bool hit) {
  (void)z; (void)code; (void)prod; (void)type_code; (void)salmon_aux; (void)key; (void)hit;
  if (hit) {
    return 0.0;
  }
  return NAN;
}

// 원자 하나가 Benson 쪽 합에 더하는 값. 해당 없으면 NAN.
double atom_delta(int z, int code, int prod, int type_code, int salmon_aux) {
  int key = prod;
  bool hit = false;
  if (z != 6) {
    if (z == 7) {
      key = salmon_aux;
      if (key == 0xad) {
        return 0.0;
      }
      else if (key == 0xb3) {
        return 0.0;
      }
      else {
        {
          const int _s4 = code;
          do {
            if (_s4 == 0x1d) {
              key = prod;
              if (key < 0x106) {
                if (key == 0x105) {
                  return 0.0;
                }
                else {
                  {
                    const int _s9 = key;
                    do {
                      if (_s9 == 1) {
                        if (type_code != 4) {
                          return NAN;
                        }
                        break;
                      }
                      else if (_s9 == 2) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 3) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 4 || _s9 == 0x79) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 8) {
                        return 0.0;
                      }
                      else if (_s9 == 9) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0xb) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x11) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x13) {
                        return 0.0;
                      }
                      else if (_s9 == 0x16) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x1d) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x21) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x22) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x2c) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x33) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x3a) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x42) {
                        return 0.0;
                      }
                      else if (_s9 == 0x44) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x4a) {
                        return 0.0;
                      }
                      else if (_s9 == 0x56) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x5d) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 99) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x6f) {
                        return 0.0;
                      }
                      else if (_s9 == 0xa4) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0xa7) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0xac) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0xbb) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0xd4) {
                        return 0.0;
                      }
                      else if (_s9 == 0xf2) {
                        return 0.0;
                      }
                      else {
                        return NAN;
                      }
                    } while (0);
                  }
                }
              }
              else if (key < 0x232) {
                if (key == 0x231) {
                  return 0.0;
                }
                else {
                  {
                    const int _s9 = key;
                    do {
                      if (_s9 == 0x11e) {
                        return 0.0;
                      }
                      else if (_s9 == 0x121) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x13f) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x14e) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x155) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x176) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x197) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x1ed) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x1f5) {
                        return 0.0;
                        break;
                      }
                      else if (_s9 == 0x20f) {
                        return 0.0;
                      }
                      else {
                        return NAN;
                      }
                    } while (0);
                  }
                }
              }
              else if (key < 0xdb6) {
                if (key == 0xdb5) {
                  return 0.0;
                }
                if (key < 0x602) {
                  if (key == 0x601) {
                    return 0.0;
                  }
                  else if (key < 0x432) {
                    if (key == 0x431) {
                      return 0.0;
                    }
                    if (key == 0x242) {
                      return 0.0;
                    }
                    else if (key == 0x2db) {
                      return 0.0;
                    }
                    else {
                      if (key == 0x385) {
                        return 0.0;
                      }
                      if (key != 0x3b2) {
                        return NAN;
                      }
                      return 0.0;
                    }
                  }
                  else {
                    if (key == 0x47b) {
                      return 0.0;
                    }
                    if (key == 0x4ea) {
                      return 0.0;
                    }
                    if (key != 0x5b6) {
                      return NAN;
                    }
                    return 0.0;
                  }
                }
                else if (key < 0x8f7) {
                  if (key == 0x8f6) {
                    return 0.0;
                  }
                  else if (key == 0x72d) {
                    return 0.0;
                  }
                  else {
                    if (key == 0x809) {
                      return 0.0;
                    }
                    if (key != 0x895) {
                      return NAN;
                    }
                    return 0.0;
                  }
                }
                else if (key == 0xb17) {
                  return 0.0;
                }
                else {
                  if (key != 0xc65) {
                    if (key == 0xc6b) {
                      return 0.0;
                    }
                    return NAN;
                  }
                  return 0.0;
                }
              }
              else if (key < 0x2146) {
                if (key == 0x2145) {
                  return 0.0;
                }
                else if (key < 0x1530) {
                  if (key == 0x152f) {
                    return 0.0;
                  }
                  if (key == 0x117d) {
                    return 0.0;
                  }
                  else if (key == 0x12eb) {
                    return 0.0;
                  }
                  else if (key == 0x1361) {
                    return 0.0;
                  }
                  else {
                    if (key != 0x1439) {
                      return NAN;
                    }
                    return 0.0;
                  }
                }
                else if (key == 0x1823) {
                  return 0.0;
                }
                else if (key == 0x1c0d) {
                  return 0.0;
                }
                else {
                  if (key != 0x20bd) {
                    return NAN;
                  }
                  return 0.0;
                }
              }
              else if (key < 0x314a) {
                if (key == 0x3149) {
                  return 0.0;
                }
                else if (key == 0x2e1b) {
                  return 0.0;
                }
                else if (key == 0x3046) {
                  return 0.0;
                }
                else {
                  if (key != 0x308b) {
                    return NAN;
                  }
                  return 0.0;
                }
              }
              else {
                if (key == 0x6cf1) {
                  return 0.0;
                }
                if (key != 0x10981) {
                  if (key == 0x19a53) {
                    return 0.0;
                  }
                  return NAN;
                }
                return 0.0;
              }
              break;
            }
            else if (_s4 == 0x1f) {
              {
                const int _s7 = prod;
                do {
                  if (_s7 == 1) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 2) {
                    return 0.0;
                  }
                  else if (_s7 == 3) {
                    return 0.0;
                  }
                  else if (_s7 == 0xb) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0xd) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x11) {
                    return 0.0;
                  }
                  else if (_s7 == 0x1d) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x1f) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x25) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x2b) {
                    return 0.0;
                  }
                  else if (_s7 == 0x35) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0xa7) {
                    return 0.0;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
              break;
            }
            else if (_s4 == 0x25) {
              {
                const int _s7 = prod;
                do {
                  if (_s7 == 2) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 3) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0xb) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0xd) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x11) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x1d) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0x1f) {
                    return 0.0;
                  }
                  else if (_s7 == 0x35) {
                    return 0.0;
                    break;
                  }
                  else if (_s7 == 0xa7) {
                    return 0.0;
                  }
                  else {
                    return NAN;
                  }
                } while (0);
              }
              break;
            }
            else if (_s4 == 0x29 || _s4 == 0x2b || _s4 == 0x2f || _s4 == 0xb5) {
              break;
            }
            else {
              return NAN;
            }
          } while (0);
        }
      }
    }
    else {
      if (z != 8) {
        return NAN;
      }
      if (code == 0x35) {
        key = prod;
        if (key < 0x14f) {
          if (key == 0x14e) {
            return 0.0;
          }
          else {
            {
              const int _s6 = key;
              do {
                if (_s6 == 1) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 2) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 3) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 4) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 9) {
                  return 0.0;
                }
                else if (_s6 == 0xb) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x11) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x16) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x1d) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x1f) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x21) {
                  return 0.0;
                }
                else if (_s6 == 0x22) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x2b) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x35) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x3e) {
                  return 0.0;
                }
                else if (_s6 == 0x56) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x5d) {
                  return 0.0;
                }
                else if (_s6 == 0x6a) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xa7) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xbb) {
                  return 0.0;
                }
                else {
                  return NAN;
                }
              } while (0);
            }
          }
        }
        else if (key < 0x72e) {
          if (key == 0x72d) {
            return 0.0;
          }
          else {
            if (key == 0x197) {
              return 0.0;
            }
            if (key == 0x20f) {
              return 0.0;
            }
            if (key == 0x385) {
              return 0.0;
            }
            else {
              if (key != 0x3c1) {
                return NAN;
              }
              return 0.0;
            }
          }
        }
        else {
          if (key != 0x12eb) {
            if (key == 0x1439) {
              return 0.0;
            }
            if (key == 0x6cf1) {
              return 0.0;
            }
            return NAN;
          }
          return 0.0;
        }
      }
    }
    return 0.0;
  }
  {
    const int _s1 = code;
    do {
      if (_s1 == 2) {
        if (key < 0x122) {
          if (key == 0x121) {
            return 0.0;
          }
          else {
            {
              const int _s6 = key;
              do {
                if (_s6 == 2) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 3) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 4) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 6) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 7) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 8) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 9) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xb) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xc) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xe) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x10) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x11) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x16) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x18) {
                  return 0.0;
                }
                else if (_s6 == 0x1d) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x22) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x26) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x2c) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x33) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x35) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x38) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x39) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x3a) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x3e) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x44) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x4c) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x56) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x57) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x58) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x6a) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x74) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x77) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x79) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x85) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x88) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x94) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x98) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xa7) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xac) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xbb) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xd4) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xe8) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0xf2) {
                  return 0.0;
                }
                else {
                  return NAN;
                }
              } while (0);
            }
          }
        }
        else if (key < 0x248) {
          if (key == 0x247) {
            return 0.0;
          }
          else {
            {
              const int _s6 = key;
              do {
                if (_s6 == 0x128) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x13e) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x143) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x148) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x14e) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x158) {
                  return 0.0;
                }
                else if (_s6 == 0x169) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x176) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x197) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x1a8) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x1e4) {
                  return 0.0;
                  break;
                }
                else if (_s6 == 0x1ed) {
                  return 0.0;
                }
                else {
                  return NAN;
                }
              } while (0);
            }
          }
        }
        else {
          if (0xe14 < key) {
            if (key < 0x37da) {
              if (key == 0x37d9) {
                return 0.0;
              }
              else if (key < 0x26b8) {
                if (key != 0x26b7) {
                  if (key == 0x15f2) {
                    return 0.0;
                  }
                  else {
                    if (key == 0x1ab5) {
                      return 0.0;
                    }
                    if (key != 0x1ce4) {
                      hit = key == 0x20eb;
                      return atom_tail_a(z, code, prod, type_code, salmon_aux, key, hit);
                    }
                    return 0.0;
                  }
                  return 0.0;
                }
                return 0.0;
              }
              else if (key == 0x29c5) {
                return 0.0;
              }
              else {
                if (key == 0x321a) {
                  return 0.0;
                }
                if (key != 0x3596) {
                  return NAN;
                }
                return 0.0;
              }
            }
            else if (key < 0x26d27) {
              if (key == 0x26d26) {
                return 0.0;
              }
              if (key == 0x3931) {
                return 0.0;
              }
              else if (key == 0x4f73) {
                return 0.0;
              }
              else {
                if (key == 0x13693) {
                  return 0.0;
                }
                if (key != 0x1fd11) {
                  return NAN;
                }
                return 0.0;
              }
            }
            else {
              if (key == 0x2fd9a) {
                return 0.0;
              }
              if (key == 0xacad1) {
                return 0.0;
              }
              else {
                if (key != 0x170ce9) {
                  return NAN;
                }
                return 0.0;
              }
            }
          }
          if (key == 0xe14) {
            return 0.0;
          }
          else if (key < 0x693) {
            if (key == 0x692) {
              return 0.0;
            }
            if (key < 0x48f) {
              if (key == 0x48e) {
                return 0.0;
              }
              if (key == 0x2db) {
                return 0.0;
              }
              else if (key == 0x349) {
                return 0.0;
              }
              else {
                if (key != 0x385) {
                  if (key == 0x3da) {
                    return 0.0;
                  }
                  return NAN;
                }
                return 0.0;
              }
            }
            else if (key == 0x4ea) {
              return 0.0;
            }
            else {
              if (key != 0x5a4) {
                if (key == 0x5cc) {
                  return 0.0;
                }
                hit = key == 0x601;
                if (hit) {
                  return 0.0;
                }
                return NAN;
              }
              return 0.0;
            }
          }
          else if (key < 0x91d) {
            if (key == 0x91c) {
              return 0.0;
            }
            if (key == 0x70a) {
              return 0.0;
            }
            else {
              if (key == 0x72d) {
                return 0.0;
              }
              if (key != 0x7b4) {
                if (key == 0x89c) {
                  return 0.0;
                }
                return NAN;
              }
              return 0.0;
            }
          }
          else if (key == 0xa66) {
            return 0.0;
          }
          else {
            if (key == 0xaf9) {
              return 0.0;
            }
            if (key != 0xafc) {
              return NAN;
            }
            return 0.0;
          }
        }
        return 0.0;
      }
      else if (_s1 == 3) {
        if (0x13f < key) {
          if (key < 0x386) {
            if (key == 0x385) {
              return 0.0;
            }
            else if (key < 0x248) {
              if (key == 0x247) {
                return 11.1;
              }
              else {
                if (key == 0x14e) {
                  return 0.0;
                }
                if (key == 0x169) {
                  return 60.2;
                }
                else {
                  if (key != 0x1ed) {
                    return NAN;
                  }
                  return -37.0;
                }
              }
            }
            else {
              if (key != 0x349) {
                if (key != 899) {
                  return NAN;
                }
                return 0.0;
              }
              return -1.9;
            }
          }
          else if (key < 0xb18) {
            if (key == 0xb17) {
              return 0.0;
            }
            else {
              if (key == 0x3c1) {
                return 0.0;
              }
              if (key == 0x601) {
                return -36.3;
              }
              else {
                if (key != 0x8e7) {
                  return NAN;
                }
                return -12.0;
              }
            }
          }
          else {
            if (key != 0x12eb) {
              if (key != 0x2293) {
                return NAN;
              }
              return 0.0;
            }
            return -3.0;
          }
          return 0.0;
        }
        if (key == 0x13f) {
          return 0.5;
        }
        break;
      }
      else if (_s1 == 7) {
        if (key != 1) {
          if (key == 2) {
            return 0.0;
          }
          else if (key == 7) {
            return 0.0;
          }
          else {
            if (key == 0xb) {
              return 0.0;
            }
            if (key != 0x11) {
              return NAN;
            }
            return 0.0;
          }
        }
        return 0.0;
      }
      else if (_s1 == 0xb) {
        {
          const int _s4 = key;
          do {
            if (_s4 == 1) {
              return 0.0;
            }
            else if (_s4 == 2) {
              return 0.0;
              break;
            }
            else if (_s4 == 3) {
              return 0.0;
            }
            else if (_s4 == 7) {
              return 0.0;
            }
            else if (_s4 == 0xb) {
              return 0.0;
            }
            else if (_s4 == 0x11) {
              return 0.0;
            }
            else if (_s4 == 0x13) {
              return 31.3;
              break;
            }
            else if (_s4 == 0x1d) {
              return 14.8;
              break;
            }
            else if (_s4 == 0x1f) {
              return -7.2;
              break;
            }
            else if (_s4 == 0x25) {
              return 18.1;
              break;
            }
            else if (_s4 == 0x29) {
              return 9.7;
              break;
            }
            else if (_s4 == 0x2b) {
              return -6.6;
              break;
            }
            else if (_s4 == 0x35) {
              return 0.0;
            }
            else if (_s4 == 0xa7) {
              return 15.9;
            }
            else {
              return NAN;
            }
          } while (0);
        }
        return 0.0;
      }
      else if (_s1 == 0xd) {
        if (key < 0x1152) {
          if (key == 0x1151) {
            return 0.0;
          }
          if (key == 0x625) {
            return 0.0;
          }
          else {
            if (key != 0x743) {
              if (key == 0x895) {
                return 0.0;
              }
              if (key == 0x1033) {
                return 0.0;
              }
              return NAN;
            }
            return 0.0;
          }
        }
        if (key != 0x1477) {
          if (key == 0x14ab) {
            return 0.0;
          }
          if (key == 0x6cdd) {
            return 0.0;
          }
          return NAN;
        }
        return 0.0;
      }
      else if (_s1 == 0x11) {
        if (0x121 < key) {
          if (key < 0x386) {
            if (key == 0x385) {
              return 0.0;
            }
            else if (key < 0x248) {
              if (key == 0x247) {
                return 0.0;
              }
              else {
                if (key == 0x13f) {
                  return 0.0;
                }
                if (key == 0x173) {
                  return 0.0;
                }
                else {
                  if (key != 0x1ed) {
                    return NAN;
                  }
                  return 0.0;
                }
              }
            }
            else {
              if (key != 0x349) {
                if (key == 899) {
                  return 0.0;
                }
                return NAN;
              }
              return 0.0;
            }
          }
          else if (key < 0xafa) {
            if (key == 0xaf9) {
              return 0.0;
            }
            else if (key == 0x431) {
              return 0.0;
            }
            else if (key == 0x601) {
              return 0.0;
            }
            else {
              if (key != 0x72d) {
                return NAN;
              }
              return 0.0;
            }
          }
          else {
            if (key == 0x12eb) {
              return 0.0;
            }
            if (key != 0x2293) {
              return NAN;
            }
            return 0.0;
          }
        }
        if (key == 0x121) {
          return -20.5;
        }
        {
          const int _s4 = key;
          do {
            if (_s4 == 2) {
              return 0.0;
              break;
            }
            else if (_s4 == 3) {
              return -10.2;
            }
            else if (_s4 == 4) {
              return 0.0;
              break;
            }
            else if (_s4 == 6) {
              return 7.0;
            }
            else if (_s4 == 9) {
              return 0.0;
              break;
            }
            else if (_s4 == 0xb) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x16) {
              return 0.0;
            }
            else if (_s4 == 0x1d) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x22) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x33) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x3a) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x57) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x6a) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x79) {
              return 54.8;
            }
            else if (_s4 == 0x9f) {
              return 0.0;
              break;
            }
            else if (_s4 == 0xcb) {
              return 0.0;
              break;
            }
            else if (_s4 == 0xd1) {
              return 0.0;
            }
            else {
              return NAN;
            }
          } while (0);
        }
      }
      else if (_s1 == 0x13 || _s1 == 0x17) {
        return 0.0;
      }
      else if (_s1 == 0xa7) {
        if (0x13f < key) {
          if (key < 0x432) {
            if (key == 0x431) {
              return 0.0;
            }
            if (key < 0x228) {
              if (key == 0x227) {
                return 0.0;
              }
              else {
                if (key == 0x14e) {
                  return 0.0;
                }
                if (key == 0x155) {
                  return 0.0;
                }
                else {
                  if (key == 0x169) {
                    return 0.0;
                  }
                  if (key == 0x197) {
                    return 0.0;
                  }
                  else {
                    if (key != 0x20f) {
                      return NAN;
                    }
                    return 0.0;
                  }
                }
              }
            }
            else if (key == 0x247) {
              return 0.0;
            }
            else if (key == 0x24d) {
              return 0.0;
            }
            else {
              if (key == 0x275) {
                return 0.0;
              }
              if (key == 0x349) {
                return 0.0;
              }
              else {
                if (key != 899) {
                  return NAN;
                }
                return 0.0;
              }
            }
          }
          else if (key < 0x12ec) {
            if (key == 0x12eb) {
              return 0.0;
            }
            else if (key == 0x601) {
              return 0.0;
            }
            else if (key == 0x72d) {
              return 0.0;
            }
            else {
              if (key == 0xaf9) {
                return 0.0;
              }
              if (key == 0xb15) {
                return 0.0;
              }
              else {
                if (key != 0xc65) {
                  return NAN;
                }
                return 0.0;
              }
            }
          }
          else {
            if (key == 0x1481) {
              return 0.0;
            }
            if (key == 0x1c0d) {
              return 0.0;
            }
            if (key == 0x2293) {
              return 0.0;
            }
            if (key != 0x6cf1) {
              return NAN;
            }
            return 0.0;
          }
        }
        if (key == 0x13f) {
          return 0.0;
        }
        {
          const int _s4 = key;
          do {
            if (_s4 == 1 || _s4 == 3) {
              return 0.0;
              break;
            }
            else if (_s4 == 6) {
              return 0.0;
              break;
            }
            else if (_s4 == 9) {
              return 0.0;
              break;
            }
            else if (_s4 == 0xb) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x1d) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x1f) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x21) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x25) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x3a) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x3e) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x4a) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x56) {
              return 0.0;
            }
            else if (_s4 == 0x57) {
              return 0.0;
              break;
            }
            else if (_s4 == 0x6a) {
              return 0.0;
              break;
            }
            else if (_s4 == 0xa7) {
              return 0.0;
            }
            else {
              return NAN;
            }
          } while (0);
        }
      }
      else {
        return NAN;
      }
    } while (0);
  }
  {
    const int _s1 = key;
    do {
      if (_s1 == 1 || _s1 == 0xb) {
        return 0.0;
      }
      else if (_s1 == 2) {
        return 0.0;
      }
      else if (_s1 == 3) {
        return 0.0;
      }
      else if (_s1 == 4) {
        return 0.0;
        break;
      }
      else if (_s1 == 6) {
        return 0.0;
        break;
      }
      else if (_s1 == 9) {
        return 0.0;
        break;
      }
      else if (_s1 == 0x11) {
        return 0.0;
      }
      else if (_s1 == 0x13) {
        return 44.8;
        break;
      }
      else if (_s1 == 0x16) {
        return 0.0;
      }
      else if (_s1 == 0x1d) {
        return 24.0;
        break;
      }
      else if (_s1 == 0x1f) {
        return 4.5;
        break;
      }
      else if (_s1 == 0x22) {
        return -0.6;
        break;
      }
      else if (_s1 == 0x25) {
        return 0.0;
      }
      else if (_s1 == 0x2b) {
        return -10.5;
        break;
      }
      else if (_s1 == 0x33) {
        return 19.5;
        break;
      }
      else if (_s1 == 0x35) {
        return 0.0;
        break;
      }
      else if (_s1 == 0x39) {
        return 32.1;
        break;
      }
      else if (_s1 == 0x3a) {
        return -17.8;
        break;
      }
      else if (_s1 == 0x56) {
        return -25.3;
        break;
      }
      else if (_s1 == 0x57) {
        return -10.4;
        break;
      }
      else if (_s1 == 0x5d) {
        return -18.4;
        break;
      }
      else if (_s1 == 0x6a) {
        return 0.0;
        break;
      }
      else if (_s1 == 0x79) {
        return 0.0;
      }
      else if (_s1 == 0x9f) {
        return 0.0;
      }
      else if (_s1 == 0xa7) {
        return 0.0;
      }
      else {
        return NAN;
      }
    } while (0);
  }
  return 0.0;
}

// 고리 하나가 Benson 쪽 합에 더하는 값. 해당 없으면 0.0.
double ring_delta(int sz, int n_C, int n_CO, int n_N, int n_O, int n_arCC, int n_sing, int n_sing2d, int n_dblCC, int n_other) {
  bool hit = false;
  {
    const int _s1 = sz;
    do {
      if (_s1 == 3) {
        if (n_C == 3) {
          if ((n_sing == 3) && (n_dblCC == 0)) {
            return 0.0;
          }
        }
        else if (((n_C == 2) && (n_sing == 3)) && (n_O == 1)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 4) {
        if (n_C == 4) {
          if ((n_sing == 4) && (n_dblCC == 0)) {
            return 0.0;
          }
        }
        else if (((n_C == 2) && (n_CO == 2)) && ((n_sing == 3 && (n_dblCC == 1)))) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 5) {
        if (n_C == 5) {
          if (n_sing == 5) {
            if (n_dblCC + n_arCC == 0) {
              return 0.0;
            }
          }
          else if (n_sing == 4) {
            if (((n_dblCC == 1) && (n_arCC == 0)) && (n_other == 0)) {
              return 0.0;
            }
          }
          else if ((((n_sing == 3) && (n_dblCC == 2)) && (n_arCC == 0)) && (n_other == 0)) {
            return 0.0;
          }
        }
        else {
          if (n_C == 4) {
            if (n_sing != 5) {
              if (n_sing == 4) {
                if (((n_N == 1) && (n_dblCC == 2)) && ((n_arCC == 0 && (n_other == 0)))) {
                  return 0.0;
                }
                else {
                  if ((((n_O != 1) || (n_dblCC != 1)) || (n_arCC != 0)) || (n_other != 0)) {
                    break;
                  }
                  return 0.0;
                }
              }
              else {
                if (((n_sing != 3) || (n_O != 1)) || (n_dblCC != 2)) {
                  break;
                }
                return 0.0;
              }
            }
            if ((n_N == 1) && (n_dblCC + n_arCC == 0)) {
              return 0.0;
            }
            hit = n_O == 1;
          }
          else {
            if (n_C == 3) {
              if (n_N == 2) {
                if ((((n_sing == 4) && (n_dblCC == 1)) && (n_arCC == 0)) && (n_other == 0)) {
                  return 0.0;
                }
              }
              else if ((((n_N == 1) && (n_O == 1)) && ((n_sing == 3 && ((n_dblCC == 2 && (n_arCC == 0)))))) && (n_other == 0)) {
                return 0.0;
              }
              break;
            }
            if ((((n_C != 2) || (n_N != 2)) || ((n_O != 1 || ((n_sing != 3 || (n_dblCC != 2)))))) || (n_arCC != 0)) {
              break;
            }
            hit = n_other == 0;
          }
          if (hit) {
            return 0.0;
          }
        }
        break;
      }
      else if (_s1 == 6) {
        if (n_C == 6) {
          if (n_sing == 6) {
            if (n_dblCC + n_arCC == 0) {
              return 0.0;
            }
          }
          else if ((((n_sing == 5) && (n_dblCC == 1)) && (n_arCC == 0)) && (n_other == 0)) {
            return 0.0;
          }
        }
        else if (n_C == 5) {
          if (n_sing == 6) {
            if ((n_N == 1) && (n_dblCC + n_arCC == 0)) {
              return 0.0;
            }
            else {
              if (n_O != 1) {
                break;
              }
              return 0.0;
            }
          }
        }
        else if (n_C == 4) {
          if (((n_N == 2) && (n_sing == 6)) && ((n_dblCC == 0 && ((n_arCC == 0 && (n_other == 0))))) ) {
            return 0.0;
          }
          if ((((n_CO == 1) && (n_N == 1)) && (n_sing == 6)) && (((n_dblCC == 0 && (n_arCC == 0)) && (n_other == 0)))) {
            return 0.0;
          }
        }
        else if (((n_C == 2) && (n_CO == 2)) && (((n_O == 2 && (((n_sing == 6 && (n_dblCC == 0)) && (n_arCC == 0)))) && (n_other == 0)))) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 7) {
        if (n_C == 7) {
          if (n_sing == 7) {
            if (n_dblCC + n_arCC == 0) {
              return 0.0;
            }
          }
          else if ((((n_sing == 4) && (n_dblCC == 3)) && (n_arCC == 0)) && ((n_other == 0 && (n_sing2d == 2)))) {
            return 0.0;
          }
        }
        break;
      }
      else if (_s1 == 8) {
        if (((n_C == 8) && (n_sing == 8)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 0xc) {
        if (((n_C == 0xc) && (n_sing == 0xc)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 0xe) {
        if (((n_C == 0xe) && (n_sing == 0xe)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 0xf) {
        if (((n_C == 0xf) && (n_sing == 0xf)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 0x10) {
        if (((n_C == 0x10) && (n_sing == 0x10)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
        break;
      }
      else if (_s1 == 0x11) {
        if (((n_C == 0x11) && (n_sing == 0x11)) && (n_dblCC + n_arCC == 0)) {
          return 0.0;
        }
      }
    } while (0);
  }
  return 0.0;
}

}  // namespace salmon_stray_table
}  // namespace gsi

