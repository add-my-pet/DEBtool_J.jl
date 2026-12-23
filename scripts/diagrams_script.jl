# test script environment for producing diagrams
using DEBtool_J

# Base.show tests
std()
abj()
ArrheniusResponse()
LifeCycle(
    Embryo() => Birth(),
    Juvenile() => Dimorphic(Female(Puberty()), Male(Puberty())),
    Adult() => Dimorphic(Female(Ultimate()), Male(Ultimate())),
)
hex_animal(2; temperatureresponse=ArrheniusResponse())

org = std_animal(;
    temperatureresponse = ArrheniusResponse(),
    lifecycle = LifeCycle(
        Embryo() => Birth(),
        Juvenile() => Dimorphic(Female(Puberty()), Male(Puberty())),
        Adult() => Dimorphic(Female(Ultimate()), Male(Ultimate())),
    ),
)
