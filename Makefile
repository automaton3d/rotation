# Makefile.cuda - Versão simples e funcional

NVCC = nvcc
NVCC_FLAGS = -O2 -arch=sm_70

SDL_INC = 
SDL_LIB = 

TARGET = continuous_rotation_cuda

all: $(TARGET)

$(TARGET): continuous_rotation_cuda.cu
	$(NVCC) $(NVCC_FLAGS) $(if $(SDL_INC),-I$(SDL_INC)) continuous_rotation_cuda.cu \
		-o $@ $(if $(SDL_LIB),-L$(SDL_LIB)) -lSDL3 -lcudart -lm

headless:
	$(NVCC) $(NVCC_FLAGS) -DNO_SDL continuous_rotation_cuda.cu -o continuous_rotation_headless -lcudart -lm

clean:
	rm -f *.o $(TARGET) continuous_rotation_headless *.exe 2>/dev/null || true