# Compiler options shared by all targets.
if(MSVC)
  add_compile_options(/W4 /permissive- /utf-8 /Zc:__cplusplus /EHsc /bigobj)
  add_compile_definitions(_CRT_SECURE_NO_WARNINGS NOMINMAX)
  # FESAPI's interface passes C++ objects across its DLL boundary: both sides use the DLL runtime
  if(STRATONIX_STATIC_RUNTIME AND NOT STRATONIX_WITH_FESAPI)
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()
else()
  add_compile_options(-Wall -Wextra -Wpedantic -Wno-sign-compare -Wno-missing-field-initializers)
  # No fused multiply-add: results stay the same bytes whatever the processor (MSVC: off by default with
  # /fp:precise).
  add_compile_options(-ffp-contract=off)
  if(STRATONIX_SANITIZE)
    # -O1 as the sanitisers' own guides advise: without it the tests take many times longer
    add_compile_options(-O1 -fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=undefined)
    add_link_options(-fsanitize=address,undefined)
  endif()
  if(STRATONIX_STATIC_RUNTIME AND NOT STRATONIX_SANITIZE AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_link_options(-static-libstdc++ -static-libgcc)
  endif()
endif()
# Floating point: no fast-math anywhere (determinism and parity tests depend on it).
