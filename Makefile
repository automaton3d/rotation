# Makefile — build the pure CA 3D rotation (MSVC via nmake)

CC     = cl
CFLAGS = /Ox /W3 /MD /nologo

# Caminhos apontando para a pasta correta do SDL3 no seu vcpkg
SDL_INC = /I"E:\vcpkg\installed\x64-windows\include"
SDL_LIB = "E:\vcpkg\installed\x64-windows\lib\SDL3.lib" shell32.lib

all: deep_rot.exe

deep_rot.exe: deep_rot.c
	$(CC) $(CFLAGS) $(SDL_INC) deep_rot.c $(SDL_LIB) /Fe:deep_rot.exe /link /SUBSYSTEM:CONSOLE

clean:
	-del /q *.obj *.exe 2>nul