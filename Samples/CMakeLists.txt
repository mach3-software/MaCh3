set(HEADERS
    SampleBinningInfo.h
    BinningHandler.h
    SampleHandlerInterface.h
    SampleHandlerBase.h
    SampleHandlerBase.txx
    SampleHandlerFunctional.h
    SampleStructs.h
    SampleInfo.h
    EventInfo.h
    OscillationHandler.h
)

add_library(Samples SHARED
    BinningHandler.cpp
    SampleHandlerInterface.cpp
    SampleHandlerBase.cpp
    OscillationHandler.cpp
)

target_link_libraries(Samples PUBLIC Splines NuOscillator)
target_link_libraries(Samples PRIVATE MaCh3Warnings)

target_include_directories(Samples PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/../>
    $<INSTALL_INTERFACE:include>
)

set_target_properties(Samples PROPERTIES
    PUBLIC_HEADER "${HEADERS}"
    EXPORT_NAME Samples)

install(TARGETS Samples
        EXPORT MaCh3-targets
        LIBRARY DESTINATION lib/
        PUBLIC_HEADER DESTINATION include/Samples)


add_library(MaCh3::Samples ALIAS Samples)
#This is to export the target properties of MaCh3
#Anything that links to "MaCh3" will get all of these target properties
target_link_libraries(MaCh3 INTERFACE Samples)
list(APPEND mach3_libs Samples)
