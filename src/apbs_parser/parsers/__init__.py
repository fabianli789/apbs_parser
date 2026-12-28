from nomad.config.models.plugins import ParserEntryPoint
from pydantic import Field


class NewParserEntryPoint(ParserEntryPoint):
    parameter: int = Field(0, description='Custom configuration parameter')

    def load(self):
        from apbs_parser.parsers.parser import NewParser

        return NewParser(**self.model_dump())


parser_entry_point = NewParserEntryPoint(
    name='NewParser',
    description='New parser entry point configuration.',
<<<<<<< ours
    mainfile_name_re='^.*Calculation\.in$',
=======
    mainfile_name_re=r'.*\.newmainfilename',
>>>>>>> theirs
)
