

class Sample:
    """One analysed sample: its name plus attributes added during the run."""

    def __init__(self, name):
        """
        Start a sample with its ``name``; other attributes come later through add().

        :param name: Identifier used for the sample, field or output.
        :type name: str

        :returns: None.
        :rtype: None
        """
        self.name = name

    def add(self, key, value):
        """
        Attach a named analysis attribute to the sample.

        :param key: Field or column name to retrieve or update.
        :type key: str
        :param value: Value to inspect, convert or format.
        :type value: object

        :returns: None.
        :rtype: None
        :raises ValueError: Expected key and val to be provided.
        """

        if not key:
            raise ValueError("Expected key and val to be provided.")
        setattr(self, key, value)
